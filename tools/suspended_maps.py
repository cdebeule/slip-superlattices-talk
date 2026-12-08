"""suspended_maps.py: the raster figures of the free-standing moirés, from the fields that MoireRelaxBuckling's
studies/Suspended-TBG/Export-Fields.jl writes (fields/<system>_<theta>_<box>.bin): maps of the mid-surface height hbar,
and 3D views of the two layers in the style of the title slide (top layer colored by the stacking energy).
Usage: python3 tools/suspended_maps.py [FIELDS_FOLDER] [views]; writes figures/suspended/*.png ("views": the 3D views
only). The fields of the 3D views are kept in tools/data/suspended/fields (xz-compressed, CDB, Dec 8: "save the data if
you need to replot"), so the views can be remade without the study's folder. CDB, Dec 8 (21:08): the 3D views in the
talk's stacking-energy palette (svgkit.ENERGY); the poster-palette views are kept in figures/suspended/poster_palette."""
import json
import os
import pathlib
import sys

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
ARGS = [a for a in sys.argv[1:] if a != "views"]
FIELDS = pathlib.Path(ARGS[0] if ARGS else
                      os.environ.get("SUSPENDED_FIELDS", "/home/claude/moirerelaxbuckling/studies/Suspended-TBG/fields"))
KEPT = ROOT / "tools" / "data" / "suspended" / "fields"     # the fields of the 3D views, xz-compressed
OUT = ROOT / "figures" / "suspended"
sys.path.insert(0, str(ROOT / "tools"))
from svgkit import ENERGY as _ENERGY                       # noqa: E402  (the talk's palette, as the 2D maps)
ENERGY = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in _ENERGY], float) / 255
CELLS = {1.0: "1x1", 2.0: "2x1", 3.0: "sqrt3"}


def load(system, theta, box):
    name = f"{system}_{theta:.2f}_{box}.bin"
    if (FIELDS / name).exists():
        raw = (FIELDS / name).read_bytes()
    else:                                                    # the kept copy
        import lzma
        raw = lzma.decompress((KEPT / f"{name}.xz").read_bytes())
    n = int(np.frombuffer(raw[:8], np.int64)[0])
    x0, x1, Lnm, th, cell = np.frombuffer(raw[8:48], np.float64)
    hb, h1, h2, E = np.frombuffer(raw[48:], np.float32).reshape(4, n, n).astype(float)   # [y, x]
    return dict(n=n, xs=np.linspace(x0, x1, n), L=Lnm, theta=th, cell=CELLS[cell], hb=hb, h1=h1, h2=h2, E=E)


def energy_rgb(t):
    s = np.clip(t, 0, 1) * (len(ENERGY) - 1)
    i = np.minimum(s.astype(int), len(ENERGY) - 2)
    f = (s - i)[..., None]
    return ENERGY[i] * (1 - f) + ENERGY[i + 1] * f


def diverging(t):
    """white at 0, blue below and red above (t in [-1, 1]), as RdBu_r without its darkest ends"""
    import matplotlib
    cm = matplotlib.colormaps["RdBu_r"]
    return cm(0.5 + 0.44 * np.clip(t, -1, 1))[..., :3]


def window(F, xs, w):
    k = np.abs(xs) <= w + 1e-9
    return F[np.ix_(k, k)], xs[k]


EPS0 = {"tbg": 0.0, "ghbn": 0.0187, "ghbnsc": 0.0187}    # lattice mismatch of the study (G/hBN: the package's)


def moire_turn(system, theta):
    """the angle (rad) that turns the moiré lattice of (system, theta) into the moiré frame of the talk, where a moiré
    lattice vector points along y (as for twisted bilayer graphene): the G/hBN moiré turns with theta in the lab frame"""
    e, t = EPS0[system], np.radians(theta)
    rot = lambda a: np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    M = (1 + e / 2) * rot(t / 2) - (1 - e / 2) * rot(-t / 2)
    v = np.linalg.inv(M) @ np.array([-1.0, 0.0])
    ang = np.arctan2(v[1], v[0])
    return (np.pi / 2 - ang + np.pi / 6) % (np.pi / 3) - np.pi / 6    # the smallest turn, modulo 60 degrees


def aa_sites(system, theta, w):
    """the AA points of the rigid moiré in [-w, w]² (units L), in the moiré frame: phi0 = M r = 0 modulo the lattice,
    with MoireRelax's M = (1 + e/2) R(theta/2) - (1 - e/2) R(-theta/2) and lattice vectors (-1/2, sqrt3/2), (-1, 0)"""
    e, t = EPS0[system], np.radians(theta)
    rot = lambda a: np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    M = (1 + e / 2) * rot(t / 2) - (1 - e / 2) * rot(-t / 2)
    a1, a2 = np.array([-0.5, np.sqrt(3) / 2]), np.array([-1.0, 0.0])
    Mi = rot(moire_turn(system, theta)) @ np.linalg.inv(M)
    L = (np.linalg.norm(Mi @ a1) + np.linalg.norm(Mi @ a2)) / 2
    K = int(3 * w) + 3
    pts = [Mi @ (i * a1 + j * a2) / L for i in range(-K, K + 1) for j in range(-K, K + 1)]
    return [(float(x), float(y)) for x, y in pts if abs(x) <= w + 1e-9 and abs(y) <= w + 1e-9]


def hbar_map(system, theta, box, w=1.5, px=520):
    """a PNG of hbar over [-w, w]² (units L) in the moiré frame (moire_turn), red up and blue down, scaled to its own
    extreme; returns the metadata"""
    from scipy.interpolate import RegularGridInterpolator
    q = load(system, theta, box)
    f = RegularGridInterpolator((q["xs"], q["xs"]), q["hb"].T)          # hb[y, x]
    xs = np.linspace(-w, w, 241)
    X, Y = np.meshgrid(xs, xs)                                          # [y, x], the moiré frame

    def sample(extra=0.0):
        c, s_ = np.cos(-moire_turn(system, theta) - extra), np.sin(-moire_turn(system, theta) - extra)
        return f(np.column_stack([(c * X - s_ * Y).ravel(), (s_ * X + c * Y).ravel()])).reshape(X.shape)
    hb = sample()
    extra = 0.0                                              # the turn that shows a chosen domain (nematic, below)
    if system == "ghbn":
        # a nematic state breaks C3: of its three equivalent domains (120 degree turns about AA, an exact symmetry of the
        # model) show the one whose strongest first-shell component lies along b1 = (4 pi/sqrt3, 0)/L, for every angle
        win = np.outer(np.hanning(len(xs)), np.hanning(len(xs)))
        amps = []
        for k in range(3):
            ang = 2 * np.pi * k / 3
            bx, by = 4 * np.pi / np.sqrt(3) * np.cos(ang), 4 * np.pi / np.sqrt(3) * np.sin(ang)
            amps.append(abs((win * (hb - hb.mean()) * np.exp(-1j * (bx * X + by * Y))).sum()))
        k = int(np.argmax(amps))
        if max(amps) > 1.2 * min(amps) and k:
            extra = -2 * np.pi * k / 3
            hb = sample(extra)
    hb = hb - hb.mean()
    if system.startswith("ghbn"):
        hb = -hb                                             # seen from the graphene side (graphene on top)
    vmax = float(np.abs(hb).max())
    rgb = diverging(hb / max(vmax, 1e-9))
    im = Image.fromarray((rgb[::-1] * 255).astype(np.uint8)).resize((px, px), Image.BICUBIC)   # y up
    OUT.mkdir(parents=True, exist_ok=True)
    name = f"map_{system}_{theta:.2f}_{box}"
    im.save(OUT / f"{name}.png", optimize=True)
    rigid = aa_sites(system, theta, w)
    return dict(name=name, theta=theta, box=box, cell=q["cell"], L=q["L"], vmax=vmax, w=w,
                rms=float(np.sqrt((hb ** 2).mean())), aa=relaxed_aa(system, theta, box, w, extra, rigid),
                aa_rigid=rigid)


AA_RELAXED = ROOT / "tools" / "data" / "suspended" / "aa_relaxed.json"


def relaxed_aa(system, theta, box, w, extra, rigid):
    """the dots of a map: the AA points of the relaxed state (CDB, Dec 8, 23:10), where the local stacking is exactly
    AA (tools/aa_registry.jl and tools/aa_points.py; one per moiré cell, none added by folds), turned into the map's
    frame like the map itself (moire_turn and the turn that shows a chosen nematic domain); the rigid moiré's AA
    sites where they have not been computed"""
    if not AA_RELAXED.exists():
        return rigid
    pts = json.loads(AA_RELAXED.read_text()).get(f"{system}_{theta:.2f}_{box}")
    if pts is None:
        return rigid
    a = moire_turn(system, theta) + extra
    c, s_ = np.cos(a), np.sin(a)
    out = [(float(c * x - s_ * y), float(s_ * x + c * y)) for x, y, _ in pts]
    return [(x, y) for x, y in out if abs(x) <= w + 0.02 and abs(y) <= w + 0.02]   # those on the frame too


def view_3d(system, theta, box, R=1.4, zx=4.0, elev=36, azim=-60, ntex=22, power=0.5, fname=None):
    """the two layers as in the title slide: the bottom layer gray, the top layer colored by the stacking energy
    (E**power: 0.5, the title's square-root scale, shows weak shifts), 82 % opaque; heights and the interlayer distance exaggerated zx times; honeycomb textures of
    lattice constant L/ntex, twisted (TBG) or mismatched (G/hBN) so that they make a moiré of period L"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
    from scipy.interpolate import RegularGridInterpolator

    q = load(system, theta, box)
    L = q["L"] * 10                                          # Å
    xs = q["xs"] * L
    hb0 = q["hb"].mean()
    top, bot = q["h1"] - hb0, q["h2"] - hb0
    if system.startswith("ghbn"):                            # layer 2 is graphene: show it on top (z -> -z)
        top, bot = -(q["h2"] - hb0), -(q["h1"] - hb0)
    ztop = RegularGridInterpolator((xs, xs), top.T * zx)    # heights and the interlayer distance, zx times
    zbot = RegularGridInterpolator((xs, xs), bot.T * zx)
    gint = RegularGridInterpolator((xs, xs), q["E"].T)
    Rr = R * L
    corners = [np.array([Rr * np.cos(np.radians(60 * k)), Rr * np.sin(np.radians(60 * k))]) for k in range(7)]   # flat top
    N = 140
    tri_pts, tris = [], []
    for k in range(6):
        P0, P1, P2 = np.zeros(2), corners[k], corners[k + 1]
        idx = {}
        for i in range(N + 1):
            for j in range(N + 1 - i):
                idx[(i, j)] = len(tri_pts)
                tri_pts.append(P0 + (P1 - P0) * i / N + (P2 - P0) * j / N)
        for i in range(N):
            for j in range(N - i):
                tris.append((idx[(i, j)], idx[(i + 1, j)], idx[(i, j + 1)]))
                if j < N - i - 1:
                    tris.append((idx[(i + 1, j)], idx[(i + 1, j + 1)], idx[(i, j + 1)]))
    P, T = np.array(tri_pts), np.array(tris)
    light = np.array([-0.5, 0.5, 0.75])
    light /= np.linalg.norm(light)

    def shading(V):
        e1, e2 = V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]
        nrm = np.cross(e1, e2)
        nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
        nrm *= np.sign(nrm[:, 2:3])
        return np.clip(nrm @ light, 0, 1)

    Vt, Vb = np.column_stack([P, ztop(P)]), np.column_stack([P, zbot(P)])
    dt, db = shading(Vt), shading(Vb)
    rgb_t = np.clip(energy_rgb(gint(P)[T].mean(axis=1) ** power) * (0.84 + 0.18 * dt[:, None]) + 0.06 * dt[:, None] ** 8, 0, 1)
    rgb_b = np.clip(np.array([0.90, 0.90, 0.91]) * (0.82 + 0.20 * db[:, None]), 0, 1)

    # textures: the bottom layer and the top layer, twisted by ±t/2 (TBG) or the top one scaled (G/hBN), with an atom
    # of each at the origin (AA there, as phi0 = M r = 0)
    inside = lambda p: np.all([(p @ np.array([np.cos(np.radians(60 * k + 30)), np.sin(np.radians(60 * k + 30))]))
                               <= Rr * np.sqrt(3) / 2 + 1e-9 for k in range(6)], axis=0)
    if system == "tbg":
        a_b = a_t = L * 2 * np.sin(np.arcsin(1 / (2 * ntex)))
        rot_b, rot_t = -np.arcsin(1 / (2 * ntex)), np.arcsin(1 / (2 * ntex))
    else:
        eps = 1 / ntex
        a_t, a_b, rot_b, rot_t = L * eps / (1 + eps), L * eps, 0.0, 0.0

    def lattice(a, rot, zf, lift):
        c, s = np.cos(rot), np.sin(rot)
        Rm = np.array([[c, -s], [s, c]])
        a1, a2 = Rm @ np.array([a, 0.0]), Rm @ np.array([a / 2, a * np.sqrt(3) / 2])
        tau = (a1 + a2) / 3
        K = int(Rr / a * 1.3) + 2
        I, J = np.meshgrid(np.arange(-K, K + 1), np.arange(-K, K + 1))
        A = I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2
        segs = []
        for b in (tau, tau - a1, tau - a2):
            p, qq = A, A + b
            ok = inside(p) & inside(qq)
            t = np.linspace(0, 1, 4)[None, :, None]
            pts = p[ok][:, None, :] + t * (qq[ok] - p[ok])[:, None, :]
            z = zf(pts.reshape(-1, 2)).reshape(pts.shape[:2]) + lift
            segs += list(np.concatenate([pts, z[..., None]], axis=2))
        return segs

    seg_b, seg_t = lattice(a_b, rot_b, zbot, 0.4), lattice(a_t, rot_t, ztop, 0.4)
    zlo, zhi = Vb[:, 2].min(), Vt[:, 2].max()

    def frame():
        fig = plt.figure(figsize=(6.0, 4.0), dpi=300)
        fig.patch.set_alpha(0.0)
        ax = fig.add_axes([0, 0, 1, 1], projection="3d", computed_zorder=False)
        ax.set_facecolor((1, 1, 1, 0))
        ax.set_xlim(-Rr, Rr)
        ax.set_ylim(-Rr, Rr)
        ax.set_zlim(zlo, zhi)
        ax.set_box_aspect((2 * Rr, 2 * Rr, zhi - zlo))
        ax.view_init(elev=elev, azim=azim)
        ax.set_axis_off()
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
    # 1. One saved lowest state of MoireRelaxBuckling's studies/Suspended-TBG (free-standing, no substrate or tension),
    #    its fields exported by Export-Fields.jl on a 321 x 321 grid over ±2 moiré periods.
    # 2. Two sheets, the layers at hbar ± d/2 with the local interlayer distance d, cut to a hexagon of circumradius R
    #    (units L), with heights and d exaggerated zx times; for graphene on hBN the graphene layer is drawn on top.
    # 3. The top sheet is colored by the stacking energy of the local registry (bending shift included), scaled from
    #    its minimum (0) to its maximum (1) over all registries, to the power `power`; drawn 82 % opaque.
    # 4. Honeycomb textures of lattice constant L/22 (texture only), twisted or mismatched so they make a moiré of
    #    period L with AA at the origin, as the computed moiré.
    img = over(over(bottom, topsurf, alpha=0.82), toplines, alpha=1.0)
    pic = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8), "RGBA")
    pic = pic.crop(pic.getbbox())
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / (fname or f"view3d_{system}_{theta:.2f}_{box}.png")
    pic.save(out, optimize=True)
    return dict(name=out.stem, size=pic.size, L=q["L"], theta=theta, box=box, cell=q["cell"])


MAPS = {"tbg": [0.6, 0.85, 1.0, 2.0, 3.0, 3.5], "ghbnsc": [0.0, 0.6, 1.2, 2.0, 3.0], "ghbn": [0.0, 1.2, 2.0, 3.0]}
VIEW = {"fixed": {"tbg": 1.0, "ghbnsc": 0.0}, "free": {"tbg": 1.0, "ghbnsc": 0.0}}

if __name__ == "__main__":
    meta = {}
    if "views" not in sys.argv[1:]:
        for system, thetas in MAPS.items():
            for th in thetas:
                for box in ("free", "iso", "fixed"):
                    m = hbar_map(system, th, box)
                    meta[m["name"]] = m
        (OUT / "maps.json").write_text(json.dumps(meta, indent=1))
    for box in ("fixed", "free"):                            # the 3D views of the main slide, on the energy bar's linear scale
        print(view_3d("tbg", VIEW[box]["tbg"], box, R=1.45, zx=5.0, elev=32, power=1.0))
        print(view_3d("ghbnsc", VIEW[box]["ghbnsc"], box, R=1.3, zx=4.0, elev=36, power=1.0))
    print(len(meta), "maps")

"""figures/tbg_flat_bands.svg from the output of bm/bm_flat_bands.jl: the bands of twisted bilayer graphene at 2° and at
the model's magic angle (flat bands in crimson, the color of the magic-angle marker), and the bandwidth of the two
central bands against the twist. Usage, from the repository root: python3 tools/flat_bands_figure.py bm_output"""
import pathlib
import sys

import numpy as np

import svgkit as sk

data = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "bm_output")
d = np.loadtxt(data / "bandwidth.csv", delimiter=",")
thetas, W = d[:, 0], d[:, 1]
d = np.loadtxt(data / "magic_scan.csv", delimiter=",")
fine, Wf = d[:, 0], d[:, 1]
tm = float(fine[np.argmin(Wf)])
ticks = np.loadtxt(data / "ticks.csv", delimiter=",")
res = {}
for th in (2.0, tm):
    d = np.loadtxt(data / f"bands_{th:.4f}.csv", delimiter=",")
    res[th] = (d[:, 0], ticks, 1000 * d[:, 1:])

EMAX = 200.0
_clip = [0]


def band_panel(x0, y0, w, h, xs, ticks, E, label, ylabels=True, central_color="#000000"):
    _clip[0] += 1
    cid = f"bandclip{_clip[0]}"
    X = lambda t: x0 + w * t
    Y = lambda e: y0 + h / 2 - (h / 2) * e / EMAX
    g = f'<defs><clipPath id="{cid}"><rect x="{x0:.3f}" y="{y0:.3f}" width="{w:.3f}" height="{h:.3f}"/></clipPath></defs>'
    for t in ticks[1:-1]:
        g += sk.line(X(t), y0, X(t), y0 + h, color="#cfcfcf", sw=0.15)
    grey, central = "", ""
    dim = E.shape[1]
    for b in range(dim):
        e = E[:, b]
        if e.max() < -EMAX * 1.5 or e.min() > EMAX * 1.5:
            continue
        pts = [(X(t), Y(v)) for t, v in zip(xs, e)]
        if b in (dim // 2 - 1, dim // 2):
            central += sk.polyline(pts, color=central_color, sw=0.45)
        else:
            grey += sk.polyline(pts, color="#9a9a9a", sw=0.25)
    g += f'<g clip-path="url(#{cid})">{grey}{central}</g>'
    g += sk.rect(x0, y0, w, h, sw=0.2)
    for t, name in zip(ticks, ("K", "Γ", "M", "K′")):
        g += sk.text(X(t), y0 + h + 3.0, name, sk.SZ["label"], anchor="middle")
    for e in (-200, -100, 0, 100, 200):
        g += sk.line(x0 - 0.8, Y(e), x0, Y(e), sw=0.2)
        if ylabels:
            g += sk.text(x0 - 1.4, Y(e) + 0.65, str(e).replace("-", "−"), sk.SZ["small"], anchor="end")
    g += sk.text(x0 + w / 2, y0 - 1.6, label, sk.SZ["label"], anchor="middle")
    return g


def width_panel(x0, y0, w, h):
    g = sk.rect(x0, y0, w, h, sw=0.2)
    th0, th1, lo, hi = 0.8, 3.0, 1.0, 1000.0
    X = lambda t: x0 + w * (t - th0) / (th1 - th0)
    Y = lambda v: y0 + h - h * (np.log10(v) - np.log10(lo)) / (np.log10(hi) - np.log10(lo))
    g += sk.polyline([(X(t), Y(max(1000 * v, lo))) for t, v in zip(thetas, W)], sw=0.45)
    g += sk.circle(X(tm), Y(max(1000 * Wf.min(), lo)), 0.7, sk.C["period"])
    for v, lab in ((1, "1"), (10, "10"), (100, "100"), (1000, "1000")):
        g += sk.line(x0 - 0.8, Y(v), x0, Y(v), sw=0.2) + sk.text(x0 - 1.4, Y(v) + 0.65, lab, sk.SZ["small"], anchor="end")
    for t in (1, 2, 3):
        g += (sk.line(X(t), y0 + h, X(t), y0 + h + 0.8, sw=0.2)
              + sk.text(X(t), y0 + h + 3.0, f"{t}°", sk.SZ["small"], anchor="middle"))
    g += sk.text(x0 + w / 2, y0 + h + 6.2, "twist angle", sk.SZ["label"], anchor="middle")
    g += sk.text(x0 + w / 2, y0 - 1.6, "the two central bands", sk.SZ["label"], anchor="middle")
    g += (f'<text transform="translate({x0 - 7.8:.2f},{y0 + h / 2:.2f}) rotate(-90)" font-family="Noto Sans" '
          f'font-size="{sk.SZ["label"]}" text-anchor="middle">bandwidth (meV)</text>')
    g += sk.text(X(tm) + 1.6, Y(max(1000 * Wf.min(), lo)) - 1.2, "magic angle", sk.SZ["small"], color=sk.C["period"])
    return g


bw, bh, gap = 34.0, 36.0, 5.0
Wtot, Htot = 9.0 + 2 * bw + gap + 17.0 + 44.0 + 2.0, 4.0 + bh + 8.5
body = band_panel(9.0, 4.0, bw, bh, *res[2.0], "θ = 2°")
body += band_panel(9.0 + bw + gap, 4.0, bw, bh, *res[tm], "magic angle: flat bands", ylabels=False,
                   central_color=sk.C["period"])
body += (f'<text transform="translate(2.2,{4.0 + bh / 2:.2f}) rotate(-90)" font-family="Noto Sans" '
         f'font-size="{sk.SZ["label"]}" text-anchor="middle">energy (meV)</text>')
body += width_panel(9.0 + 2 * bw + gap + 17.0, 4.0, 44.0, bh)
out = sk.ROOT / "figures" / "tbg_flat_bands.svg"
out.write_text(sk.document(body, round(Wtot, 2), round(Htot, 2), "tbg_flat_bands"))
print("wrote", out, f"(magic angle {tm:.4f}°, bandwidth {1000 * Wf.min():.2f} meV)")

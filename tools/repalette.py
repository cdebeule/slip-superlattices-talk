"""repalette.py: recolor the stacking-energy panels of the Patterned-Bernal poster maps (figures/patterned/*_maps.png,
from tools/patterned_panels.py) from the poster's palette (svgkit.ENERGY_POSTER, the study's ENERGY_COLORS) to the
talk's (svgkit.ENERGY), CDB, Dec 8 (21:08): "check if the new palette is applied everywhere". Each pixel of the right
panel (the stacking energy and its color bar, right of the white gap between the two panels) that lies on the poster
palette's color curve (within TOL in RGB) is moved to the same point of the talk's curve; everything else (labels,
their white halos, the scale bar) is left as it is. The poster-palette images are kept in figures/patterned/poster_palette.
Usage, from anywhere: python3 tools/repalette.py"""
import pathlib
import shutil
import sys

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from svgkit import ENERGY, ENERGY_POSTER  # noqa: E402

TOL = 14.0                                                    # RGB distance to the curve (0-255)


def curve(pal, n=1201):
    c = np.array([[int(h[k:k + 2], 16) for k in (1, 3, 5)] for h in pal], float)
    t = np.linspace(0, 1, n)
    s = t * (len(c) - 1)
    i = np.minimum(s.astype(int), len(c) - 2)
    f = (s - i)[:, None]
    return c[i] * (1 - f) + c[i + 1] * f


def recolor(src, dst):
    im = np.asarray(Image.open(src).convert("RGB")).astype(float)
    a = im.mean(axis=2)
    white = (a > 245).all(axis=0)
    gaps, start = [], None                                    # the white gap between the two panels
    for x, w in enumerate(white):
        if w and start is None:
            start = x
        if not w and start is not None:
            if x - start > 15 and start > 0:
                gaps.append((start, x))
            start = None
    x0 = gaps[0][1]
    old, new = curve(ENERGY_POSTER), curve(ENERGY)
    part = im[:, x0:].reshape(-1, 3)
    out = part.copy()
    for k in range(0, len(part), 20000):                      # nearest point of the old curve, in chunks
        p = part[k:k + 20000]
        d = ((p[:, None, :] - old[None, :, :]) ** 2).sum(axis=2)
        j = d.argmin(axis=1)
        ok = np.sqrt(d[np.arange(len(p)), j]) < TOL
        out[k:k + 20000][ok] = new[j[ok]]
    im[:, x0:] = out.reshape(im.shape[0], -1, 3)
    Image.fromarray(np.clip(np.round(im), 0, 255).astype(np.uint8), "RGB").save(dst, optimize=True)
    return x0


if __name__ == "__main__":
    folder = ROOT / "figures" / "patterned"
    keep = folder / "poster_palette"
    keep.mkdir(exist_ok=True)
    for name in ("stripes_maps", "holes_maps", "bumps_maps"):
        src = folder / f"{name}.png"
        if not (keep / src.name).exists():
            shutil.copy2(src, keep / src.name)                # the poster-palette original
        print(name, "right panel from column", recolor(keep / src.name, src))

"""patterned_panels.py: the substrate-height and stacking-energy maps of the Patterned-Bernal study (MoireRelaxBuckling,
studies/Patterned-Bernal/figures/{stripes,bumps,holes}_poster_maps.png, CDB's poster figures): the first two panels
of each, for the opening slide of part 3 (holes: the bumps turned by S6 until the holes are run, two panels). Usage: python3 tools/patterned_panels.py [FIGURES_FOLDER]"""
import pathlib
import sys

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else
                   "/home/claude/moirerelaxbuckling/studies/Patterned-Bernal/figures")
OUT = ROOT / "figures" / "patterned"


def first_two(png):
    """the image up to the second white gap between columns (the first two panels), trimmed"""
    im = Image.open(png).convert("RGB")
    a = np.asarray(im.convert("L"))
    white = (a > 245).all(axis=0)
    gaps, start = [], None
    for x, w in enumerate(white):
        if w and start is None:
            start = x
        if not w and start is not None:
            if x - start > 15 and start > 0:
                gaps.append((start, x))
            start = None
    x1 = gaps[1][0] if len(gaps) > 1 else im.size[0]
    im = im.crop((0, 0, x1, im.size[1]))
    a = np.asarray(im.convert("L"))
    ys, xs = np.where(a < 245)
    return im.crop((xs.min(), ys.min(), xs.max() + 1, ys.max() + 1))


def center_labels(im, panel=1, pad=6, thresh=30):
    """the stacking labels (AA, AB, BA) of a 1D map moved to the middle of its square (CDB, Dec 8, 23:30: "can the
    label be moved more to the center of the figure"). The 1D field is uniform along x, so each row of the square is
    one color: a label is erased by repainting its box in the row colors and pasted back, box and halo, centered on
    the square. panel: which square (0: substrate height, 1: stacking energy); idempotent"""
    a = np.asarray(im.convert("RGB")).astype(int)
    dark = a.sum(axis=2) < 150
    cols = np.where(dark.sum(axis=0) > 0.38 * a.shape[0])[0]       # the frames' vertical lines, two pixels each
    edges = [c for i, c in enumerate(cols) if i == 0 or c - cols[i - 1] > 1]
    x0, x1 = edges[2 * panel] + 4, edges[2 * panel + 1] - 2
    rows = np.where(dark[:, x0:x1].sum(axis=1) > 0.9 * (x1 - x0))[0]  # the square's top and bottom lines (the first
    runs = [r for i, r in enumerate(rows) if i == 0 or r - rows[i - 1] > 1]   # two runs; the color bar's come after)
    y0, y1 = runs[0] + 4, runs[1] - 2
    sq = a[y0:y1, x0:x1]
    med = np.median(sq, axis=1)
    mask = np.abs(sq - med[:, None, :]).sum(axis=2) > thresh
    from scipy import ndimage
    lab, n = ndimage.label(ndimage.binary_dilation(mask, iterations=pad))
    out = a.copy()
    boxes = ndimage.find_objects(lab)
    sprites = [(sl, a[y0 + sl[0].start:y0 + sl[0].stop, x0 + sl[1].start:x0 + sl[1].stop].copy()) for sl in boxes]
    for sl, _ in sprites:                                            # erase: the row colors
        out[y0 + sl[0].start:y0 + sl[0].stop, x0 + sl[1].start:x0 + sl[1].stop] = med[sl[0], None, :]
    xc = (x0 + x1) / 2
    for sl, spr in sprites:                                          # paste, centered on the square
        w = spr.shape[1]
        xs = int(round(xc - w / 2))
        out[y0 + sl[0].start:y0 + sl[0].stop, xs:xs + w] = spr
    return Image.fromarray(out.astype(np.uint8)), n


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for name in ("stripes", "bumps", "holes"):
        im = first_two(SRC / f"{name}_poster_maps.png")
        if name == "stripes":
            im, n = center_labels(im)
            print("labels centered:", n)
        im.save(OUT / f"{name}_maps.png", optimize=True)
        print(name, im.size)

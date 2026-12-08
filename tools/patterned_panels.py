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


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for name in ("stripes", "bumps", "holes"):
        im = first_two(SRC / f"{name}_poster_maps.png")
        im.save(OUT / f"{name}_maps.png", optimize=True)
        print(name, im.size)

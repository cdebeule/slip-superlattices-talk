"""layout_check.py: the white space above and below the content of every slide in talk.tex (CDB, Dec 8: "how can we
implement this in our workflow automatically?").

Each slide (the last subslide of a frame) is rendered with rsvg-convert and the bounding box of its content measured,
leaving out the citations in the corners (green pixels in the top 6 mm or the bottom 5 mm of the slide). Rules, from
the style section of the README: the top and bottom white space about equal, slightly more at the bottom, and neither
much below the 4 mm gap under the header. A slide is flagged when its top gap is outside TOP, its bottom gap outside
BOTTOM, or the bottom gap minus the top gap outside BALANCE (mm).
Usage: python3 tools/layout_check.py [talk.tex]; prints one line per slide and the flagged ones last."""
import pathlib
import re
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

ROOT = pathlib.Path(__file__).resolve().parent.parent
PXMM = 8.0                                        # pixels per mm
# the rules for the layout frame of the generators (BODY_H, the slides of the old footer), shifted by the extra white
# space that the taller slides put above and below it (svgkit: H, Y0)
from svgkit import Y0  # noqa: E402
TOP, BOTTOM, BALANCE = (3.5 - Y0, 6.5 - Y0), (3.5 - Y0, 7.5 - Y0), (-0.5, 2.5)


def slides(tex):
    """(title, file) of each slide of talk.tex, in order: the last subslide of \\slides, skipping full pages"""
    out = []
    for line in tex.splitlines():
        line = line.split("%")[0]
        for m in re.finditer(r"\\slides(?:\[[^]]*\])?\{([^}]*)\}\{([^}]*)\}\{(\d+)\}", line):
            out.append((m.group(1), f"{m.group(2)}-{m.group(3)}"))
        for m in re.finditer(r"\\slide(?:\[[^]]*\])?\{([^}]*)\}\{([^}]*)\}", line):
            out.append((m.group(1), m.group(2)))
    return out


def gaps(svg):
    """(top, bottom, left, right) white space of the content in mm, the corner citations left out"""
    with tempfile.NamedTemporaryFile(suffix=".png") as f:
        subprocess.run(["rsvg-convert", "-d", str(25.4 * PXMM), "-p", str(25.4 * PXMM), "-b", "white", "-o", f.name,
                        str(svg)], check=True)
        a = np.asarray(Image.open(f.name).convert("RGB")).astype(int)
    h, w, _ = a.shape
    ink = a.min(axis=2) < 235
    green = (a[..., 1] > a[..., 0] + 6) & (a[..., 1] > a[..., 2] + 6)       # the citations' green, anti-aliased edges
    for _ in range(2):                                                       # included: grown by two pixels
        green = green | np.roll(green, 1, 0) | np.roll(green, -1, 0) | np.roll(green, 1, 1) | np.roll(green, -1, 1)
    band = np.zeros(h, bool)
    band[: int(6 * PXMM)] = True
    band[h - int(5 * PXMM):] = True
    ink &= ~(green & band[:, None])
    rows, cols = np.where(ink.any(axis=1))[0], np.where(ink.any(axis=0))[0]
    if not len(rows):
        return None
    return rows[0] / PXMM, (h - 1 - rows[-1]) / PXMM, cols[0] / PXMM, (w - 1 - cols[-1]) / PXMM


def main(texfile=ROOT / "talk.tex"):
    tex = pathlib.Path(texfile).read_text()
    flagged = []
    print(f"{'slide':<55} {'top':>5} {'bottom':>6} {'left':>5} {'right':>5}")
    for k, (title, name) in enumerate(slides(tex), 1):
        svg = ROOT / "slides" / f"{name}.svg"
        if not svg.exists() or name.startswith(("titleslide", "outline", "acknowledgments")):
            continue                                  # full pages, the outline and dividers (centered by design)
        g = gaps(svg)
        if g is None:
            continue
        t, b, l, r = g
        bad = []
        if not TOP[0] <= t <= TOP[1]:
            bad.append("top")
        if not BOTTOM[0] <= b <= BOTTOM[1]:
            bad.append("bottom")
        if not BALANCE[0] <= b - t <= BALANCE[1]:
            bad.append("balance")
        label = f"{name} ({title})"[:55]
        print(f"{label:<55} {t:5.1f} {b:6.1f} {l:5.1f} {r:5.1f}  {' '.join(bad)}")
        if bad:
            flagged.append((label, bad))
    print(f"\n{len(flagged)} slide(s) flagged" + (":" if flagged else ""))
    for label, bad in flagged:
        print(f"  {label}: {', '.join(bad)}")


if __name__ == "__main__":
    main(*sys.argv[1:])

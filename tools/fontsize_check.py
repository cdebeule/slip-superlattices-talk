"""fontsize_check.py: the font size of every text and equation on every slide of talk.tex, as it appears on the page
(CDB, Dec 8, 23:16: "check that all fontsizes in the talk are integer pt size, so for example 5 or 7 but not 5.11111").

Walks each slide SVG with the transforms of its groups (figures are embedded scaled, so a 6 pt label of a figure drawn
at another width is not 6 pt on the slide). Text: font-size (attribute or style) times the scale, in points (1/72 in).
Equations (svgkit.eq: TexText groups, matrix(k, 0, 0, k, ...), 10 pt LaTeX at scale 1): 10 k/PT times the scale, in TeX
points. Raster images are not checked. A size is flagged when it is more than TOL from a whole number of points.
Usage: python3 tools/fontsize_check.py [talk.tex] [-v]: one line per slide with its sizes, the flagged texts after it."""
import collections
import pathlib
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from layout_check import slides  # noqa: E402  (the slides of talk.tex, in order)

ROOT = pathlib.Path(__file__).resolve().parent.parent
PT = 25.4 / 72                                     # mm per point
TOL = 0.06                                         # points
UNITS = {"px": 1.0, "pt": 1.0, "": 1.0, "mm": 1.0}  # sizes in user units (matplotlib writes px for its pt units)


def parse_transform(t):
    """the 2x3 matrix of an SVG transform attribute (translate, scale, matrix, rotate)"""
    M = np.eye(3)
    for name, args in re.findall(r"(\w+)\s*\(([^)]*)\)", t or ""):
        v = [float(a) for a in re.split(r"[\s,]+", args.strip()) if a]
        if name == "translate":
            T = np.array([[1, 0, v[0]], [0, 1, v[1] if len(v) > 1 else 0], [0, 0, 1]])
        elif name == "scale":
            T = np.diag([v[0], v[1] if len(v) > 1 else v[0], 1])
        elif name == "matrix":
            T = np.array([[v[0], v[2], v[4]], [v[1], v[3], v[5]], [0, 0, 1]])
        elif name == "rotate":
            c, s = np.cos(np.radians(v[0])), np.sin(np.radians(v[0]))
            T = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        else:
            continue
        M = M @ T
    return M


def font_size(el, inherited):
    fs = el.get("font-size")
    st = el.get("style") or ""
    m = re.search(r"font-size:\s*([\d.]+)\s*(px|pt|mm)?", st) or re.search(r"font:\s*(?:[\w-]+\s+)*?([\d.]+)(px|pt)", st)
    if m:
        return float(m.group(1))
    if fs:
        return float(re.match(r"[\d.]+", fs).group(0))
    return inherited


def walk(el, M, fs, out, path):
    tag = el.tag.split("}")[-1]
    M = M @ parse_transform(el.get("transform"))
    k = float(np.sqrt(abs(np.linalg.det(M[:2, :2]))))                # the scale of this element's units, in mm
    if tag == "g" and re.search(r"(^|-)eq\d+$", el.get("id") or "") and el.get("transform", "").startswith("matrix"):
        out.append(("math", 10 * k / PT, el.get("id"), path))           # 10 pt LaTeX at scale 1
        return
    fs = font_size(el, fs)
    if tag in ("text", "tspan") and fs is not None:
        txt = "".join(el.itertext()).strip()
        if txt and (tag == "text" or el.get("font-size") or "font-size" in (el.get("style") or "")):
            out.append(("text", fs * k / PT, txt[:40], path))
        if tag == "text":
            for ch in el:
                if ch.tag.split("}")[-1] == "tspan" and (ch.get("font-size") or "font-size" in (ch.get("style") or "")):
                    walk(ch, M, fs, out, path)
            return
    for ch in el:
        walk(ch, M, fs, out, path)


def check(svg):
    root = ET.parse(svg).getroot()
    out = []
    walk(root, np.eye(3), None, out, str(svg))
    return out


if __name__ == "__main__":
    tex = next((a for a in sys.argv[1:] if a.endswith(".tex")), str(ROOT / "talk.tex"))
    verbose = "-v" in sys.argv
    flagged = 0
    for title, f in slides(pathlib.Path(tex).read_text()):
        svg = ROOT / "slides" / f"{f}.svg"
        if not svg.exists():
            continue
        items = check(svg)
        sizes = collections.Counter(round(s, 2) for kind, s, _, _ in items if kind == "text")
        msizes = collections.Counter(round(s, 2) for kind, s, _, _ in items if kind == "math")
        bad = [(kind, s, txt) for kind, s, txt, _ in items if abs(s - round(s)) > TOL]
        flagged += bool(bad)
        print(f"{f:40s} text {dict(sorted(sizes.items()))}  math {dict(sorted(msizes.items()))}")
        for kind, s, txt in (bad if verbose else bad[:6]):
            print(f"    {kind:4s} {s:6.2f} pt  {txt}")
        if bad and not verbose and len(bad) > 6:
            print(f"    ... {len(bad) - 6} more")
    print(f"\n{flagged} slide(s) with sizes that are not whole points")

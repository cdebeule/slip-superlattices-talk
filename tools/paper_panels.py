"""paper_panels.py: crop the literature panels of the slides from the papers' PDFs (which are not in the repository).

Usage: python3 tools/paper_panels.py FOLDER [NAMES], with the PDFs in FOLDER under the names below (CDB's uploads, Dec 7
2026; the arXiv preprint as arxiv_pdf saves it).
Each panel is rendered with pdftoppm at DPI and cropped to its box (PDF points from the top left of the page, with a
small margin), then trimmed to its content; the result is figures/papers/<name>.png (or .jpg for micrographs)."""
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "figures" / "papers"
DPI = 300

# name: (pdf, page, (x0, y0, x1, y1) in pt, format, what)
PANELS = {
    "cao2018_sc": ("97614959-nature26160.pdf", 3, (121.0, 489.0, 300.0, 642.0), "png",
                   "Cao et al., Nature 556, 43 (2018), Fig. 2b: Rxx(n, T) of device M1 (1.16 deg), two superconducting "
                   "domes beside the correlated (Mott) state at half filling"),
    "regan2020_odrc": ("48a70b32-s41586-020-2092-4.pdf", 3, (43.0, 52.0, 213.0, 198.0), "png",
                       "Regan et al., Nature 579, 359 (2020), Fig. 2a: optical detection of resistance and capacitance, "
                       "insulating states at n0/3, 2n0/3 and n0 of the WSe2/WS2 moire"),
    "lu2024_fqah": ("d65b7e0b-s41586-023-07010-7.pdf", 4, (383.0, 55.0, 558.0, 193.0), "png",
                    "Lu et al., Nature 626, 759 (2024), Fig. 3c: Rxy plateaus at fractional fillings (2/5 ... 2/3) with "
                    "Rxx dips, at zero field, rhombohedral pentalayer graphene on hBN"),
    "alden2013_df": ("8c73c31f-alden-et-al-2013-strain-solitons-and-topological-defects-in-bilayer-graphene.pdf", 2,
                     (312.5, 55.0, 461.0, 160.0), "jpg",
                     "Alden et al., PNAS 110, 11256 (2013), Fig. 1C: dark-field TEM of bilayer graphene, AB (gray) and "
                     "BA (black) domains separated by domain walls"),
    "yoo2019_df": ("03d1ef1c-s41563-019-0346-z.pdf", 2, (215.8, 55.8, 547.5, 135.0), "jpg",   # the full strip (Dec 9)
                   "Yoo et al., Nat. Mater. 18, 448 (2019), Fig. 1d: dark-field TEM of TBG at 0.1, 0.4, 0.8 and 1.2 deg: "
                   "AB/BA triangles at small angles"),
    "namkoshino2020_bands": ("a5ebfb66-PhysRevB.101.099901.pdf", 4, (299.0, 265.0, 477.0, 454.0), "png",
                             "Nam and Koshino, PRB 101, 099901(E) (2020), Fig. 3(d) (corrected Fig. 9 of PRB 96, 075311): "
                             "bands and DOS of TBG at 1.05 deg, relaxed (black) and rigid (red dashed), gaps ~24-25 meV"),
    "namkoshino2020_gap": ("a5ebfb66-PhysRevB.101.099901.pdf", 5, (180.0, 66.0, 405.0, 283.0), "png",
                           "Nam and Koshino, PRB 101, 099901(E) (2020), Fig. 4(a): the gap between the flat bands and the "
                           "next ones against the twist angle, relaxed TBG"),
    "jung2015_gap": ("c78ce28a-ncomms7308.pdf", 2, (171.0, 358.0, 288.0, 523.0), "png",
                     "Jung et al., Nat. Commun. 6, 6308 (2015), Fig. 1b: the gap at the Dirac point of G/hBN against the "
                     "lattice mismatch, rigid (blue), relaxed (black), G relaxed (red); inset: with exchange"),
    "woods2014_modulus": ("87c5272a-nphys2954.pdf", 3, (167.5, 160.5, 263.0, 256.5), "jpg",
                          "Woods et al., Nat. Phys. 10, 451 (2014), Fig. 2d: Young's modulus map (PeakForce) of graphene "
                          "on hBN with a 14 nm moire: commensurate hexagons and walls"),
    "argentero2017_relaxed": ("5f76c59f-acs.nanolett.6b04360.pdf", 6, (76.0, 327.0, 296.0, 418.0), "png",
                              "Argentero et al., Nano Lett. 17, 1409 (2017), Fig. 6a,b: rigid and relaxed models of "
                              "graphene on monolayer hBN; the relaxed one is rippled with the moire"),
    "ho2021_schematic": ("aab770e9-s41928-021-00537-5.pdf", 2, (103.0, 53.0, 370.0, 158.0), "png",
                         "Ho et al., Nat. Electron. 4, 116 (2021), Fig. 1a: bilayer graphene on lithographically "
                         "patterned hBN, artificially corrugated"),
    "ho2021_afm": ("aab770e9-s41928-021-00537-5.pdf", 2, (261.0, 283.0, 370.0, 380.0), "png",
                   "Ho et al., Nat. Electron. 4, 116 (2021), Fig. 1i: AFM topography of the corrugated bilayer and its "
                   "height profile"),
    "ho2021_afm_map": ("aab770e9-s41928-021-00537-5.pdf", 2, (261.0, 284.5, 370.0, 326.0), "png",
                       "Ho et al., Nat. Electron. 4, 116 (2021), Fig. 1i (top): AFM topography of the bilayer on the "
                       "corrugated hBN (height 0 to 9.2 nm, scale bar 100 nm)"),
    "hsieh2026_afm": ("arxiv-2609.31581.pdf", 10, (159.6, 86.4, 216.0, 138.7), "png",
                      "Hsieh, ..., De Beule et al., arXiv:2609.31581 (2026), Fig. 4a (left part, without the KPFM "
                      "hexagon): AFM topography of graphene on hBN with a hexagonal lattice of nanoholes (scale bar 500 nm)"),
    "hsieh2026_pmf": ("arxiv-2609.31581.pdf", 7, (70.0, 176.0, 219.0, 330.0), "png",
                      "Hsieh, ..., De Beule et al., arXiv:2609.31581 (2026), Fig. 1b: graphene on hBN with a hexagonal "
                      "array of nanoholes: 3D view of the pseudo-magnetic field (top) and the strain (bottom)"),
}


MASKS = {"regan2020_odrc": [(41.0, 50.0, 52.0, 62.0)], "hsieh2026_pmf": [(82.0, 170.0, 101.0, 189.0)]}          # panel letters, in pt on the page
CORNERS = {"cao2018_sc": 30, "lu2024_fqah": 22, "jung2015_gap": 36, "ho2021_schematic": 40}   # px at the top left


def trim(im, pad=4, thresh=245):
    """crop to the non-white content, with a few pixels of white around it"""
    a = np.asarray(im.convert("L"))
    ys, xs = np.where(a < thresh)
    if not len(xs):
        return im
    x0, x1 = max(xs.min() - pad, 0), min(xs.max() + pad + 1, a.shape[1])
    y0, y1 = max(ys.min() - pad, 0), min(ys.max() + pad + 1, a.shape[0])
    return im.crop((x0, y0, x1, y1))


def render(folder, name):
    pdf, page, (x0, y0, x1, y1), fmt, _ = PANELS[name]
    k = DPI / 72.0
    with tempfile.TemporaryDirectory() as tmp:
        base = pathlib.Path(tmp) / "p"
        subprocess.run(["pdftoppm", "-r", str(DPI), "-png", "-f", str(page), "-l", str(page),
                        "-x", str(int(x0 * k)), "-y", str(int(y0 * k)), "-W", str(int((x1 - x0) * k)),
                        "-H", str(int((y1 - y0) * k)), str(pathlib.Path(folder) / pdf), str(base)],
                       check=True, capture_output=True)
        png = next(pathlib.Path(tmp).glob("p*.png"))
        im = Image.open(png).convert("RGB")
        for mx0, my0, mx1, my1 in MASKS.get(name, []):             # panel letters
            im.paste((255, 255, 255), (int((mx0 - x0) * k), int((my0 - y0) * k), int((mx1 - x0) * k), int((my1 - y0) * k)))
        im = trim(im)
        if name in CORNERS:                                          # a panel letter in the top-left corner
            c = CORNERS[name]
            im.paste((255, 255, 255), (0, 0, c, c))
            im = trim(im)
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"{name}.{fmt}"
    if fmt == "jpg":
        im.save(out, quality=88)
    else:
        im.save(out, optimize=True)
    return out, im.size


if __name__ == "__main__":
    folder = sys.argv[1] if len(sys.argv) > 1 else "/mnt/user-data/uploads"
    names = sys.argv[2:] or list(PANELS)
    for n in names:
        out, size = render(folder, n)
        print(f"{out.name}: {size[0]} x {size[1]} px")

"""slides3.py: mock slides of part 3, "bending gives moiré: slip superlattices". The opening slide: the hinge read
backward, the 1D and 2D results of the Patterned-Bernal study (MoireRelaxBuckling; figures/patterned from
tools/patterned_panels.py) and their experimental realizations (Ho et al. 2021; Hsieh et al. 2026)."""
from PIL import Image

from slides import FG, cite, save
from slides2 import HINGE, boxed
from svgkit import CORNER, C, SZ, columns, image, layer, mixed, text


def picture(png, cx, y, width=None, height=None):
    """a raster figure centered at cx with its top at y; returns (group, width, height)"""
    w0, h0 = Image.open(png).size
    w, h = (width, width * h0 / w0) if width else (height * w0 / h0, height)
    return image(cx - w / 2, y, w, h, png), w, h


def question():
    """CDB, Dec 8: the hinge, centered; theory on top, with only the maps' own titles (substrate height and stacking
    energy). 1D: a corrugated substrate, with Ho et al.'s 3D schematic of bilayer graphene on corrugated hBN below
    (Nat. Electron. 4, 116 (2021), Fig. 1a), well apart from the maps. 2D (CDB, Dec 8, second pass): a lattice of
    nanoholes, the patterned substrates of Tse-Ming Chen's group, with their AFM (Hsieh et al., arXiv:2609.31581,
    Fig. 4a) in the same row as the maps, at the height of the map squares, although the scales differ. The holes maps
    are the bumps run turned upside down and rotated by 180 deg (the S6 symmetry of Bernal bilayer graphene, up to terms
    in the spacing modulation; MoireRelaxBuckling, studies/Patterned-Bernal, plot_poster_maps(...; s6 = true)). The credit for the
    experiments in the bottom-right corner."""
    g = layer("hinge", boxed(80, 6.6, HINGE))
    yh, top, hmap = 15.4, 18.6, 30.0                           # headings; the maps (both rows at one height)
    sq0, sqh = 84 / 984 * hmap, 760 / 984 * hmap               # the map squares within the panels (rows 84-843 of 984)
    xl = 36.0                                                  # 1D: maps over the schematic
    t = text(xl, yh, [("1D", "b"), (": a corrugated substrate", "")], SZ["body"], anchor="middle")
    pic, w, h = picture(FG / "patterned" / "stripes_maps.png", xl, top, height=hmap)
    yb, hp = 66.2, 14.2                                        # the bottom of the schematic, its height
    ho, _, _ = picture(FG / "papers" / "ho2021_schematic.png", xl, yb - hp, height=hp)
    g += layer("1D", t + pic + ho + text(xl, yb + 3.4, "bilayer graphene on corrugated hBN", SZ["label"], anchor="middle")
               + cite(xl, yb + 6.2, "S.-C. Ho et al.", "Nat. Electron.", "4", "116 (2021)", anchor="middle"))
    hr = hmap                                                  # 2D: the row holds the AFM too
    sq0, sqh = 84 / 984 * hr, 760 / 984 * hr
    pic2, w2, _ = picture(FG / "patterned" / "holes_maps.png", 0, top, height=hr)
    wa = sqh * 235 / 217                                       # the AFM, as tall as the map squares
    x0 = 152.0 - (w2 + 3.0 + wa)                               # 2D: maps and AFM in one row, flush right
    xr = (x0 + 152.0) / 2
    pic2, _, _ = picture(FG / "patterned" / "holes_maps.png", x0 + w2 / 2, top, height=hr)
    afm, _, _ = picture(FG / "papers" / "hsieh2026_afm.png", 152.0 - wa / 2, top + sq0, height=sqh)
    c = (text(xr, yh, [("2D", "b"), (": a lattice of nanoholes", "")], SZ["body"], anchor="middle") + pic2 + afm
         + text(152.0 - wa / 2, top + sq0 - 0.9, [("experiment (AFM)", "b")], SZ["small"], anchor="middle"))
    yc = top + hr + 5.0
    c += (text(xr, yc, "graphene on hBN with nanoholes: frustrated magnetism from pseudo-Landau levels", SZ["label"],
               anchor="middle")
          + text(xr, yc + 2.8, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")],
                 SZ["cite"], anchor="middle", color=C["cite"]))
    g += layer("2D", c)
    g += layer("credit", text(CORNER["x"], CORNER["bottom"] - CORNER["dy"], [("experiments", "b"), (": Tse-Ming Chen's group", "")],
                              SZ["small"], anchor="end")
               + text(CORNER["x"], CORNER["bottom"], "NCKU and QFort", SZ["small"], anchor="end"))
    save("question", g)


def make_all():
    question()


if __name__ == "__main__":
    make_all()

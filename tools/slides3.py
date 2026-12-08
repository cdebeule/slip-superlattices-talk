"""slides3.py: mock slides of part 3, "bending gives moiré: slip superlattices". The opening slide: the hinge read
backward, the 1D and 2D results of the Patterned-Bernal study (MoireRelaxBuckling; figures/patterned from
tools/patterned_panels.py) and their experimental realizations (Ho et al. 2021; Hsieh et al. 2026)."""
from PIL import Image

from slides import FG, cite, save
from slides2 import HINGE, boxed
from svgkit import C, SZ, columns, image, layer, mixed, text


def picture(png, cx, y, width=None, height=None):
    """a raster figure centered at cx with its top at y; returns (group, width, height)"""
    w0, h0 = Image.open(png).size
    w, h = (width, width * h0 / w0) if width else (height * w0 / h0, height)
    return image(cx - w / 2, y, w, h, png), w, h


def question():
    """CDB, Dec 8: the hinge, centered; theory on top, larger, with only the maps' own titles (substrate height and
    stacking energy); the experiments of Tse-Ming Chen's group below, credited in the top-right corner (NCKU, QFort):
    Ho et al.'s 3D schematic of bilayer graphene on corrugated hBN (Nat. Electron. 4, 116 (2021), Fig. 1a) and the AFM
    of graphene on hBN with a lattice of nanoholes (Hsieh et al., arXiv:2609.31581, Fig. 4a), with a few words on what
    the latter found: frustrated magnetism of correlated electrons in the pseudo-Landau levels of the PMF superlattice"""
    g = layer("hinge", boxed(80, 6.6, HINGE))
    g += layer("credit", text(152.0, 3.6, [("experiments", "b"), (": Tse-Ming Chen's group", "")], SZ["small"], anchor="end")
               + text(152.0, 6.2, "NCKU and QFort", SZ["small"], anchor="end"))
    cx, cw = columns(2, gutter=8)
    heads = [[("1D", "b"), (": a corrugated substrate", "")], [("2D", "b"), (": a lattice of bumps", "")]]
    theory = ["stripes_maps.png", "bumps_maps.png"]
    top, hmap = 17.8, 28.0                                     # CDB, Dec 8: more room, larger captions
    for i in range(2):
        t = text(cx[i], 14.8, heads[i], SZ["body"], anchor="middle")
        pic, w, h = picture(FG / "patterned" / theory[i], cx[i], top, height=hmap)
        g += layer(f"theory {i + 1}", t + pic)
    yb = 62.8                                                  # the bottoms of the experiment pictures
    exp = [("ho2021_schematic.png", 14.4, ["bilayer graphene on corrugated hBN"],
            lambda x, y: cite(x, y, "S.-C. Ho et al.", "Nat. Electron.", "4", "116 (2021)", anchor="middle")),
           ("hsieh2026_afm.png", 15.6, ["graphene on hBN with nanoholes (AFM):", "frustrated magnetism from pseudo-Landau levels"],
            lambda x, y: text(x, y, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")],
                              SZ["cite"], anchor="middle", color=C["cite"]))]
    for i, (png, hp, cap, ref) in enumerate(exp):
        pic, w, h = picture(FG / "papers" / png, cx[i], yb - hp, height=hp)
        c = pic + "".join(text(cx[i], yb + 3.2 + 2.9 * k, line, SZ["label"], anchor="middle") for k, line in enumerate(cap))
        g += layer(f"experiment {i + 1}", c + ref(cx[i], yb + 3.2 + 2.9 * len(cap)))
    save("question", g)


def make_all():
    question()


if __name__ == "__main__":
    make_all()

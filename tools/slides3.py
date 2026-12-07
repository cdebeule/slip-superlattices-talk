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
    """CDB, Dec 8: the first slide of part 3, rebuilt (the question is the title; no "read backward"). The hinge, centered;
    theory on top: AB bilayer graphene on a corrugated substrate (1D) and on a lattice of bumps (2D), period 20 nm,
    relaxed (substrate height and the stacking energy of the local stacking; Patterned-Bernal); the experiments below,
    both from Tse-Ming Chen's group at NCKU: Ho et al.'s 3D schematic of bilayer graphene on corrugated hBN (Nat.
    Electron. 4, 116 (2021), Fig. 1a) and the AFM of graphene on hBN with a lattice of nanoholes (Hsieh et al.,
    arXiv:2609.31581, Fig. 4a)."""
    g = layer("hinge", boxed(80, 6.6, HINGE))
    cx, cw = columns(2, gutter=8)
    heads = [[("1D", "b"), (": a corrugated substrate", "")], [("2D", "b"), (": a lattice of bumps", "")]]
    theory = ["stripes_maps.png", "bumps_maps.png"]
    caps = ["the layers slip: stripes of AB, AA and BA", "a slip superlattice of AB, BA and AA"]
    top, hmap = 17.2, 23.0
    for i in range(2):
        t = text(cx[i], 14.4, heads[i], SZ["body"], anchor="middle")
        pic, w, h = picture(FG / "patterned" / theory[i], cx[i], top, height=hmap)
        t += pic + text(cx[i], top + h + 3.2, caps[i], SZ["label"], anchor="middle")
        g += layer(f"theory {i + 1}", t)
    ye, yb = 48.0, 66.0                                         # the experiments: a row of their own, bottoms at yb
    g += layer("experiments", text(80, ye, [("experiments", "b"), (": Tse-Ming Chen's group, NCKU", "")], SZ["label"],
                                   anchor="middle"))
    exp = [("ho2021_schematic.png", 14.8, "bilayer graphene on corrugated hBN",
            lambda x, y: cite(x, y, "S.-C. Ho et al.", "Nat. Electron.", "4", "116 (2021)", anchor="middle")),
           ("hsieh2026_afm.png", 16.4, "graphene on hBN with a lattice of nanoholes (AFM)",
            lambda x, y: text(x, y, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")],
                              SZ["cite"], anchor="middle", color=C["cite"]))]
    for i, (png, hp, cap, ref) in enumerate(exp):
        pic, w, h = picture(FG / "papers" / png, cx[i], yb - hp, height=hp)
        g += layer(f"experiment {i + 1}", pic + text(cx[i], yb + 2.8, cap, SZ["small"], anchor="middle")
                   + ref(cx[i], yb + 5.4))
    save("question", g)


def make_all():
    question()


if __name__ == "__main__":
    make_all()

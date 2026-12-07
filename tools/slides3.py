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
    """CDB, Dec 7: the first slide of part 3 (the question is the title). The hinge read backward; theory: AB bilayer
    graphene on a corrugated substrate (1D) and on a lattice of bumps (2D), period 20 nm, relaxed (substrate height and
    the stacking energy of the local stacking; Patterned-Bernal); experiment, both from Tse-Ming Chen's group at NCKU:
    AFM of bilayer graphene on corrugated hBN (Ho et al., Nat. Electron. 4, 116 (2021), Fig. 1i) and of graphene on hBN
    with a hexagonal lattice of nanoholes (Hsieh et al., arXiv:2609.31581, Fig. 4a)."""
    from svgkit import eq
    _, wh, _, _ = eq(HINGE, 0, 0, SZ["key"], "c")
    bw = wh + 2 * 2.5
    tail = [("read backward", "b"), ": curvature → stacking"]
    tw = mixed(0, 0, tail, SZ["body"])[1]
    x0 = 80 - (bw + 5.0 + tw) / 2
    g = layer("hinge", boxed(x0 + bw / 2, 7.4, HINGE) + mixed(x0 + bw + 5.0, 8.2, tail, SZ["body"])[0])
    cx, cw = columns(2, gutter=8)
    heads = [[("1D", "b"), (": a corrugated substrate", "")], [("2D", "b"), (": a lattice of bumps", "")]]
    theory = ["stripes_maps.png", "bumps_maps.png"]
    caps = ["theory (20 nm period): the layers slip into stripes of AB, AA and BA",
            "theory (20 nm period): a slip superlattice of AB, BA and AA"]
    afm = [("ho2021_afm_map.png", "AFM: bilayer graphene on corrugated hBN (9 nm ridges, bar 100 nm)",
            lambda x, y: cite(x, y, "S.-C. Ho et al.", "Nat. Electron.", "4", "116 (2021)", anchor="middle")),
           ("hsieh2026_afm.png", "AFM: graphene on hBN with a lattice of nanoholes",
            lambda x, y: text(x, y, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")],
                              SZ["cite"], anchor="middle", color=C["cite"]))]
    for i in range(2):
        t = text(cx[i], 18.6, heads[i], SZ["body"], anchor="middle")
        pic, w, h = picture(FG / "patterned" / theory[i], cx[i], 20.6, height=21.0)
        t += pic + text(cx[i], 20.6 + h + 2.8, caps[i], SZ["label"], anchor="middle")
        g += layer(f"theory {i + 1}", t)
        png, cap, ref = afm[i]
        pic, w, h = picture(FG / "papers" / png, cx[i], 47.4, height=12.4)
        g += layer(f"experiment {i + 1}", pic + text(cx[i], 47.4 + h + 2.6, cap, SZ["small"], anchor="middle")
                   + ref(cx[i], 47.4 + h + 5.2))
    g += layer("experiments", text(80, 69.6, "experiments: Tse-Ming Chen's group, NCKU", SZ["label"], anchor="middle"))
    save("question", g)


def make_all():
    question()


if __name__ == "__main__":
    make_all()

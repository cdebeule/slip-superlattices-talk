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
    """CDB, Dec 7: the first slide of part 3. If a moiré can bend a bilayer, can bending make a moiré? Theory: AB
    bilayer graphene on a corrugated substrate (1D) and on a lattice of bumps (2D), relaxed (substrate height and the
    stacking energy of the local stacking). Experiment: bilayer graphene on lithographically patterned hBN (Ho et al.,
    Nat. Electron. 4, 116 (2021)); graphene on hBN with a hexagonal array of nanoholes (Hsieh et al., arXiv:2609.31581)."""
    g = layer("question", text(50, 6.0, "if a moiré can bend a bilayer,", SZ["body"], anchor="middle")
              + text(50, 11.6, [("can bending make a moiré?", "b")], 3.4, anchor="middle")
              + boxed(119, 8.4, HINGE)
              + mixed(119, 16.4, [("read backward", "b"), ": curvature → stacking"], SZ["small"], "middle")[0])
    cx, cw = columns(2, gutter=8)
    heads = [[("1D", "b"), (": a corrugated substrate", "")], [("2D", "b"), (": a lattice of bumps", "")]]
    theory = ["stripes_maps.png", "bumps_maps.png"]
    caps = [[("the layers ", ""), ("slip", "b"), (": stripes of AB, AA and BA", "")],
            [("a ", ""), ("slip superlattice", "b"), (" of AB, BA and AA", "")]]
    for i in range(2):
        t = text(cx[i], 21.0, heads[i], SZ["body"], anchor="middle")
        pic, w, h = picture(FG / "patterned" / theory[i], cx[i], 23.0, height=25.0)
        t += pic + text(cx[i], 23.0 + h + 2.8, caps[i], SZ["label"], anchor="middle")
        g += layer(f"theory {i + 1}", t)
    # experiments
    pic, w, h = picture(FG / "papers" / "ho2021_schematic.png", cx[0], 54.0, height=12.6)
    e1 = (pic + text(cx[0], 54.0 + h + 2.7, "experiment: bilayer graphene on patterned hBN", SZ["small"],
                     anchor="middle")
          + cite(cx[0], 54.0 + h + 5.6, "S.-C. Ho et al.", "Nat. Electron.", "4", "116 (2021)", anchor="middle"))
    pic, w, h = picture(FG / "papers" / "hsieh2026_pmf.png", cx[1], 52.6, height=14.0)
    e2 = (pic + text(cx[1], 52.6 + h + 2.7, "experiment: Bernal graphene on hBN with nanoholes", SZ["small"],
                     anchor="middle")
          + text(cx[1], 52.6 + h + 5.6, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")],
                 SZ["cite"], anchor="middle", color=C["cite"]))
    g += layer("experiment 1D", e1) + layer("experiment 2D", e2)
    save("question", g)


def make_all():
    question()


if __name__ == "__main__":
    make_all()

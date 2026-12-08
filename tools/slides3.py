"""slides3.py: mock slides of part 3, "bending gives moiré: slip superlattices". The opening slide: the hinge read
backward, the 1D and 2D results of the Patterned-Bernal study (MoireRelaxBuckling; figures/patterned from
tools/patterned_panels.py) and their experimental realizations (Ho et al. 2021; Hsieh et al. 2026)."""
from PIL import Image

from slides import FG, cite, save
from slides2 import HINGE, boxed
import math

from svgkit import CORNER, C, SZ, circle, columns, eq, image, keybox, layer, line, mixed, polyline, text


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
    experiments in the top-right corner; under the 2D row, Hsieh et al.'s findings and the message in bullets."""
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
    yc = top + hr + 4.4                                        # CDB, Dec 8 (third pass): the experiment in bullets
    c += text(xr, yc, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")], SZ["cite"],
              anchor="middle", color=C["cite"])
    rows = [["strain: pseudo-magnetic field ", ("$", r"\sim5"), " T on a ruby lattice"],
            ["flat topological bands: frustrated magnetism"],
            ["bending also shifts the stacking: a ", ("slip superlattice", "i")]]
    xb = x0 + 2.0
    c += "".join(mixed(xb, yc + 6.2 + 4.8 * k, ["•  "] + r, SZ["body"])[0] for k, r in enumerate(rows))
    g += layer("2D", c)
    g += layer("credit", text(CORNER["x"], CORNER["top"], [("experiments", "b"), (": Tse-Ming Chen's group", "")],
                              SZ["small"], anchor="end")
               + text(CORNER["x"], CORNER["top"] + CORNER["dy"], "NCKU and QFort", SZ["small"], anchor="end"))
    save("question", g)


def bent_bilayer(x, y, R=36.0, gap=4.6, half=0.56, k=9, ra=0.75, sw=0.6):
    """a bilayer bent around a center (x, y + R) below, with the inner layer's top at y: both layers keep their atom
    spacing, so the outer layer ends short of the normal through the last inner atom by h0 times the bending angle (the
    slip, red); the radii to the ends with the bending angle, R and h0 labeled"""
    cy = y + R
    P = lambda r, t: (x + r * math.sin(t), cy - r * math.cos(t))
    arc = lambda r, t0, t1: [P(r, t0 + (t1 - t0) * i / 60) for i in range(61)]
    step = 2 * half * R / (k - 1)                               # the spacing of the atoms, the same in both layers
    inner = [-half + i * step / R for i in range(k)]
    outer = [-half + i * step / (R + gap) for i in range(k)]
    lab = SZ["label"] * 1.2
    g = "".join(line(*P(R, t), *P(R + gap, t), color="#b4b4b4", sw=0.22) for t in inner)     # the normals
    g += polyline(arc(R, -half, half), color=C["bottom"], sw=sw) + polyline(arc(R + gap, -half, half), color=C["top"], sw=sw)
    g += "".join(circle(*P(R, t), ra, C["bottom"]) for t in inner) + "".join(circle(*P(R + gap, t), ra, C["top"]) for t in outer)
    g += "".join(line(x, cy, *P(R - 1.2, t), sw=0.25, dash="0.8,0.6") for t in (-half, half))   # the radii
    g += polyline(arc(6.0, -half, half), sw=0.25)                                               # the bending angle
    g += eq(r"\Delta\alpha", x, cy - 8.4, lab, "c")[0]
    g += eq(r"R", *P(R / 2 + 1.0, -half - 0.16), lab, "c")[0]
    xm, ym = P(R + gap / 2, -half)                              # h0: left of the middle of the first normal
    g += eq(r"h_0", xm - 1.5, ym + 0.5, lab, "e")[0]
    t0, t1 = outer[-1], inner[-1]                                # the slip at the end, in red
    g += polyline(arc(R + gap + 1.3, t0, t1), color=C["slip"], sw=0.45)
    for t in (t0, t1):
        g += line(*P(R + gap + 0.6, t), *P(R + gap + 2.0, t), color=C["slip"], sw=0.45)
    xs, ys = P(R + gap + 3.2, (t0 + t1) / 2)
    g += eq(r"h_0\,\Delta\alpha", xs + 1.0, ys - 1.0, lab, "w", color=C["slip"])[0]
    return g


def heterostrain():
    """CDB, Dec 8: the abstract's claim on a slide ("the arc of the outer layer is longer than that of the inner one by
    the interlayer distance times the bending angle. If the layers slip rather than stretch, this difference becomes a
    change of stacking. The curvature therefore acts as an effective heterostrain and produces a moiré pattern whose
    period scales with the local radius of curvature"). Left: a bent bilayer whose layers keep their spacing, so the
    outer one ends short by h0 Delta alpha (the slip). Right: the strain h0/R between the layers; the hinge
    differentiated, d_i phi_j = d_i(u2 - u1)_j + h0 d_i d_j hbar, so that with slip the curvature acts as the heterostrain
    eps_ij = h0 d_i d_j hbar; the moiré period L ~ a/eps ~ aR/h0 ~ R (a = 0.25 nm, h0 = 0.34 nm: L ~ 0.7 R); AB to BA when
    the slope changes by a/(sqrt3 h0) ~ 0.4 (the Bernal shift a/sqrt3); domains and walls when L >> l ~ 6 nm, the wall
    width of the domain-wall slide. Orders of magnitude only."""
    xf = 36.0
    g = layer("bent bilayer", text(xf, 8.0, [("bent bilayer", "b"), (" (exaggerated)", "")], SZ["body"], anchor="middle")
              + bent_bilayer(xf, 16.4))
    x0, y0, dy = 75.0, 14.4, 7.6
    rows = [["outer arc longer by ", ("$", r"h_0\,\Delta\alpha"), ": strain ", ("$", r"\varepsilon\simeq h_0/R"),
             " between the layers"],
            ["the hinge: ", ("$", r"\partial_i\phi_j=\partial_i(u_2-u_1)_j+h_0\,\partial_i\partial_j\bar h")],
            ["slip rather than stretch: heterostrain ", ("$", r"\varepsilon_{ij}=h_0\,\partial_i\partial_j\bar h")],
            ["moiré period ", ("$", r"L\sim a/\varepsilon\sim aR/h_0\sim R")],
            ["AB to BA when the slope changes by ", ("$", r"a/(\sqrt{3}\,h_0)\sim0.4")],
            ["domains and walls when ", ("$", r"L\gg\ell\sim6"), " nm, as for any moiré"]]
    g += layer("argument", "".join(mixed(x0, y0 + dy * k, ["•  "] + r, SZ["body"])[0] for k, r in enumerate(rows)))
    g += layer("message", keybox(80, 67.0, [("curvature = heterostrain", "b"), (": ", ""), ("$", r"\varepsilon\sim h_0/R"),
                                            (", moiré period ", ""), ("$", r"L\sim aR/h_0")])[0])
    save("heterostrain", g)

def make_all():
    question()
    heterostrain()


if __name__ == "__main__":
    make_all()

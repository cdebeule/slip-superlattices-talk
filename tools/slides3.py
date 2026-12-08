"""slides3.py: mock slides of part 3, "bending gives moiré: slip superlattices". The opening slide: the hinge read
backward, the 1D and 2D results of the Patterned-Bernal study (MoireRelaxBuckling; figures/patterned from
tools/patterned_panels.py) and their experimental realizations (Ho et al. 2021; Hsieh et al. 2026)."""
from PIL import Image

from slides import FG, cite, fig, save
from slides2 import HINGE, boxed
import math

from svgkit import BULLET, CORNER, C, SZ, circle, columns, eq, image, keybox, layer, line, mixed, polyline, text, textwidth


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
         + text(152.0 - wa / 2, top + sq0 - 0.9, [("experiment: AFM height (nm)", "b")], SZ["small"], anchor="middle"))
    yc = top + hr + 4.4                                        # CDB, Dec 8 (third pass): the experiment in bullets
    c += afm_colorbar(152.0 - wa, top + 869 / 984 * hr, wa, 43 / 984 * hr, top + hr - 0.15)   # labels as the maps'
    c += text(xr, yc, [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")], SZ["cite"],
              anchor="middle", color=C["cite"])
    rows = [["strain: a pseudomagnetic mosaic of ", ("$", r"\sim\pm5"), " T"],      # CDB, Dec 8 (17:23): the paper's
            ["exchange: localized spins, an emergent ruby lattice (proposed)"],     # hypothesis; the slip superlattice
            ["new: bending also shifts the stacking, a ", ("slip superlattice", "i")]]  # is not in the paper
    xb, fb = x0 + 2.0, SZ["body"]                              # CDB, Dec 8 (21:08): evenly spaced; the new one marked
    for k, r in enumerate(rows):                               # by a red star in place of the bullet, not by a gap
        y = yc + 6.4 + 5.2 * k
        if k == 2:
            c += star(xb + BULLET["x"] * fb + 0.1, y - BULLET["y"] * fb, 0.42 * fb, C["slip"])
            c += mixed(xb + textwidth("•  ", fb), y, r, fb)[0]
        else:
            c += mixed(xb, y, ["•  "] + r, fb)[0]
        assert xb + mixed(0, 0, ["•  "] + r, fb)[1] < 153.0, r
    g += layer("2D", c)
    g += layer("credit", text(CORNER["x"], CORNER["top"], [("experiments", "b"), (": Tse-Ming Chen and Yi-Chun Chen", "")],
                              SZ["small"], anchor="end")
               + text(CORNER["x"], CORNER["top"] + CORNER["dy"], "NCKU and QFort", SZ["small"], anchor="end"))
    save("question", g)


AFM = ["#eae1c7", "#e7dabf", "#dbd0aa", "#dac8a2", "#d5c190", "#d1b885", "#ccae7c", "#c8a86e", "#c3a360", "#c09954",
       "#b99343", "#b08e3a", "#ab852d", "#a67d22", "#9e7522", "#9b6e23", "#956a22", "#915d23", "#8d5922", "#895123",
       "#844822", "#7e451e", "#7b3a1b", "#76371c", "#732d1b", "#692515", "#672015", "#631711", "#5d100e", "#5c0c0e",
       "#540a0d", "#50070b", "#4c050a", "#470308", "#410204", "#380200", "#360202", "#300102", "#320101", "#2a0203",
       "#270005", "#240106", "#200106", "#170305", "#110306", "#0b0102", "#0c0004", "#060000"]


def afm_colorbar(x, y, w, h, ylab, lo=-20.5, hi=9.5, ticks=(-10, 0)):
    """the color bar of the AFM (Hsieh et al., arXiv:2609.31581, Fig. 4a: -20.5 to 9.5 nm), horizontal under the image
    at the height of the maps' own color bars (CDB, Dec 8: "can we put a colorbar in the experimental AFM image"); the
    colors sampled from the paper's bar, low (dark) on the left. CDB, Dec 8 (21:08): as the maps' bars, ticks at round
    values under it and the unit in the title"""
    cols = AFM[::-1]
    n = len(cols)
    g = "".join(f'<rect x="{x + w * i / n:.3f}" y="{y:.3f}" width="{w / n + 0.03:.3f}" height="{h:.3f}" fill="{c}"/>'
                for i, c in enumerate(cols))
    g += f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="none" stroke="#000000" stroke-width="0.12"/>'
    for v in ticks:
        xv = x + w * (v - lo) / (hi - lo)
        g += line(xv, y + h, xv, y + h + 0.6, sw=0.12)
        g += text(xv, ylab, f"{v:g}".replace("-", "−"), 0.92 * SZ["label"], anchor="middle")   # as the maps' ticks
    return g


def star(cx, cy, r, color, inner=0.42):
    """a five-pointed star centered at (cx, cy), outer radius r"""
    pts = [(cx + (r if k % 2 == 0 else inner * r) * math.sin(math.pi * k / 5),
            cy - (r if k % 2 == 0 else inner * r) * math.cos(math.pi * k / 5)) for k in range(10)]
    return f'<polygon points="{" ".join(f"{a:.3f},{b:.3f}" for a, b in pts)}" fill="{color}"/>'


def bent_bilayer(x, y, R=28.0, half=0.6, k=7, ra=0.62, sw=0.55):
    """a bilayer bent around a center (x, y + R) below, with the inner layer's top at y. CDB, Dec 8 (22:29): drawn
    so that it is exactly right and reads so: both layers keep their atom spacing a (no stretch), the inner layer has k
    atoms on the normals (dashed), and the outer layer, longer by h0 Delta alpha, is drawn with h0 Delta alpha = a, so it
    holds one atom more and both layers end on the same radii (nothing missing at either end). Along the bend the outer
    atoms fall behind the normals linearly, by i a/(k - 1) at the i-th normal: the growing red marks, the slip, which
    reaches h0 Delta alpha at the right end. A slip that grows linearly along the bend is a heterostrain, here
    eps = h0/R; the drawing spans one period of the stacking, a/eps = R Delta alpha (AB to AB)."""
    gap = R / (k - 1)                                           # h0 Delta alpha = a: one atom more in the outer layer
    cy = y + R
    P = lambda r, t: (x + r * math.sin(t), cy - r * math.cos(t))
    arc = lambda r, t0, t1: [P(r, t0 + (t1 - t0) * i / 60) for i in range(61)]
    a = 2 * half * R / (k - 1)                                  # the atom spacing (mm), the same in both layers
    inner = [-half + i * a / R for i in range(k)]
    outer = [-half + j * a / (R + gap) for j in range(k + 1)]  # the last one on the right radius
    lab = SZ["label"] * 1.2
    g = "".join(line(*P(R, t), *P(R + gap, t), color="#a0a0a0", sw=0.2, dash="0.6,0.45") for t in inner)   # the normals
    g += polyline(arc(R, -half, half), color=C["bottom"], sw=sw)
    g += polyline(arc(R + gap, -half, half), color=C["top"], sw=sw)
    g += "".join(circle(*P(R, t), ra, C["bottom"]) for t in inner) + "".join(circle(*P(R + gap, t), ra, C["top"]) for t in outer)
    g += "".join(line(x, cy, *P(R - 1.2, t), sw=0.25, dash="0.8,0.6") for t in (-half, half))   # the radii
    g += polyline(arc(6.0, -half, half), sw=0.25)                                               # the bending angle
    g += eq(r"\Delta\alpha", x, cy - 8.4, lab, "c")[0]
    g += eq(r"R", *P(R / 2 + 1.0, -half - 0.16), lab, "c")[0]
    xm, ym = P(R + gap / 2, -half)                              # h0: left of the middle of the first normal
    g += eq(r"h_0", xm - 1.5, ym + 0.5, lab, "e")[0]
    rm = R + gap + 1.6                                          # the slip at each normal, clear of the atoms
    for i in range(1, k):
        t0, t1 = outer[i], inner[i]
        g += polyline(arc(rm, t0 + 0.012, t1), color=C["slip"], sw=0.5)
        g += line(*P(rm - 0.6, t1), *P(rm + 0.6, t1), color=C["slip"], sw=0.35)       # a tick on the normal
    xs, ys = P(rm + 1.6, (outer[k - 1] + inner[k - 1]) / 2)
    g += eq(r"h_0\,\Delta\alpha", xs + 0.8, ys - 0.8, lab, "w", color=C["slip"])[0]
    return g


def heterostrain():
    """CDB, Dec 8: the abstract's claim on a slide ("the arc of the outer layer is longer than that of the inner one by
    the interlayer distance times the bending angle. If the layers slip rather than stretch, this difference becomes a
    change of stacking. The curvature therefore acts as an effective heterostrain and produces a moiré pattern whose
    period scales with the local radius of curvature"). Left, a bent bilayer whose layers keep their spacing (one full
    period of the slip, bent_bilayer); right, the heterostrain eps_ij = h0 d_i d_j hbar of the relaxed AB bilayer on the
    lattice of nanoholes (|eps|: the largest principal value, max(|eps_1|, |eps_2|), not the trace;
    tools/heterostrain_map.py: 2.3 % median, 3.4 % at most: local moiré periods a/|eps| of 11 and 7 nm, those of 1.3 and
    1.9 deg twists). CDB, Dec 8 (22:29): the period. On a patterned substrate the superlattice has the substrate's period
    (20 nm here); the curvature varies within it, so a/|eps| is a local moiré period, the length over which the stacking
    would run through one period at that curvature; the stacking goes from AB to BA where the slope changes by
    a/(sqrt3 h0) ~ 0.4 across the pattern. Captions on two lines; 2-3 % in one font (LaTeX); epsilon (the talk's)."""
    import heterostrain_map as hm
    xf = 40.0
    g = layer("bent bilayer", text(xf, 5.6, [("bent bilayer", "b"), (" (exaggerated)", "")], SZ["body"], anchor="middle")
              + bent_bilayer(xf, 16.0)
              + mixed(xf, 49.8, ["outer arc longer by ", ("$", r"h_0\,\Delta\alpha"), ":"], SZ["body"], "middle")[0]
              + text(xf, 53.6, "the slip grows along the bend", SZ["body"], anchor="middle"))
    x0, top = 95.0, 9.8                                        # the map (its frame at x0 + 0 .. S, top + M .. + S)
    xm = x0 + hm.S / 2
    yv = lambda v: top + hm.M + hm.S * (1 - v / hm.VMAX)
    xb = x0 + hm.S + hm.CBGAP
    yk = top + hm.M - 1.3                                      # the line above the map: the key and the bar's label
    bar = "".join(eq(f"{v:g}", xb + hm.CBW + 1.0, yv(v), SZ["label"], "w")[0] for v in hm.TICKS)
    bar += eq(r"|\epsilon|\;(\%)", xb + hm.CBW / 2 + 1.2, yk, SZ["label"], "bc")[0]
    g += layer("computed", text(xm, 5.6, [("computed", "b"), (": AB bilayer on a lattice of nanoholes", "")], SZ["body"],
                                anchor="middle")
               + fig("bending-to-moire/heterostrain_map", x0, top, hm.WIDTH, anchor="nw") + bar
               + text(xm, yk, "dashed: hole rims", SZ["small"], anchor="middle")
               + mixed(xm, 49.8, [("$", r"|\epsilon|"), ": largest principal value of ",
                                  ("$", r"\epsilon_{ij}=h_0\,\partial_i\partial_j\bar h")], SZ["body"], "middle")[0]
               + mixed(xm, 53.6, [("$", r"\sim2\text{--}3\,\%"), ", like a twist of ", ("$", r"1\text{--}2^\circ")],
                       SZ["body"], "middle")[0])
    rows = [["the substrate sets the superlattice period; curvature, a local moiré period ", ("$", r"a/|\epsilon|\sim10"),
             " nm"],
            ["AB to BA where the slope changes by ", ("$", r"a/(\sqrt{3}\,h_0)\sim0.4")]]
    g += layer("argument", "".join(mixed(12.0, 59.8 + 5.2 * k, ["•  "] + r, SZ["body"])[0] for k, r in enumerate(rows)))
    g += layer("message", keybox(80, 70.8, [("curvature = local heterostrain", "b"), (": ", ""), ("$", r"\epsilon\sim h_0/R"),
                                            (", local moiré period ", ""), ("$", r"a/\epsilon\sim aR/h_0")])[0])
    save("heterostrain", g)


def make_all():
    question()
    heterostrain()


if __name__ == "__main__":
    make_all()

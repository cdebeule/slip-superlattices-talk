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


def question(n=3):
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
            ["exchange: localized spins, an emergent ruby lattice"],              # CDB, Dec 9: no "(proposed)"     # hypothesis; the slip superlattice
            [("new", "b"), ": bending also shifts the stacking, a ", ("slip superlattice", "i")]]  # is not in the paper
    b = ""                                                     # CDB, Dec 9 (01:05): steps: 1D; 2D; the findings
    xb, fb = x0 + 2.0, SZ["body"]                              # CDB, Dec 8 (21:08): evenly spaced; the new one marked
    for k, r in enumerate(rows):                               # by a red star in place of the bullet, not by a gap
        y = yc + 6.4 + 5.2 * k
        if k == 2:                                             # CDB, Dec 8 (23:30): gold, the size of a capital, its
            R = 0.36 * fb                                      # box centered where the bullets' disks are
            b += star(xb + BULLET["x"] * fb, y - BULLET["y"] * fb + 0.095 * R, R, STAR, stroke=STAR_EDGE)
            b += mixed(xb + textwidth("•  ", fb), y, r, fb)[0]
        else:
            b += mixed(xb, y, ["•  "] + r, fb)[0]
        assert xb + mixed(0, 0, ["•  "] + r, fb)[1] < 153.0, r
    if n >= 2:
        g += layer("2D", c)
    if n >= 3:
        g += layer("findings", b)
    wi = 40.0 * 6 / 7                                          # CDB, Dec 9 (14:07): slide 5's stacking icons again, top
    g += layer("stackings", fig("stacking_icons", CORNER["xl"] + (20.0 - 3.267) * wi / 40, -0.6, wi))   # left, so that the
    # audience keeps AA, AB and BA in mind; at 6/7 of their 40 mm (labels 6 pt, whole points), clear of the 1D heading;
    # 3.267 mm: the icons' left edge in their own 40 mm frame, put on the corner's left edge
    g += layer("credit", text(CORNER["x"], CORNER["top"], [("experiments", "b"), (": Tse-Ming Chen and Yi-Chun Chen", "")],
                              SZ["small"], anchor="end")
               + text(CORNER["x"], CORNER["top"] + CORNER["dy"], "NCKU and QFort", SZ["small"], anchor="end"))
    save(f"question-{n}", g)


AFM_STOPS = [(0.0, "#eae4cd"), (0.0625, "#dacca5"), (0.125, "#ceb380"), (0.1875, "#be9f58"), (0.25, "#aa8932"),
             (0.3125, "#9d7125"), (0.375, "#915e24"), (0.4375, "#7f4721"), (0.5, "#73301c"), (0.5625, "#641d15"),
             (0.625, "#560b0f"), (0.6875, "#480508"), (0.75, "#360103"), (0.8125, "#2c0205"), (0.875, "#210205"),
             (0.9375, "#0e0205"), (1.0, "#040000")]
# the AFM color scale of Hsieh et al. (arXiv:2609.31581, Fig. 4a), from CDB's figure (AFM.svg, Dec 8, 23:30: "there is a
# major issue with the colorbar of the experiment"): offset 0 is the top of the bar, 9.5 nm; 1 the bottom, -20.5 nm


def afm_colorbar(x, y, w, h, ylab, lo=-20.5, hi=9.5):
    """the color bar of the AFM, horizontal under the image at the height of the maps' own color bars, low (dark) on
    the left: one linear gradient with the stops of CDB's figure (it replaces colors sampled from the paper's bar, which
    came out banded and off); its ends labeled as in CDB's figure (-20.5 and 9.5 nm), as the stacking-energy bar's
    min and max"""
    stops = "".join(f'<stop offset="{1 - o:.4f}" stop-color="{c}"/>' for o, c in reversed(AFM_STOPS))
    g = (f'<defs><linearGradient id="afm-scale" x1="0" y1="0" x2="1" y2="0">{stops}</linearGradient></defs>'
         f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="url(#afm-scale)" stroke="#000000" '
         f'stroke-width="0.12"/>')
    g += text(x, ylab, f"{lo:g}".replace("-", "−"), SZ["small"])                   # whole points (CDB, 23:16)
    g += text(x + w, ylab, f"{hi:g}".replace("-", "−"), SZ["small"], anchor="end")
    return g


STAR, STAR_EDGE = "#f2a900", "#b97a00"                      # CDB, Dec 8 (23:30): a gold star


def star(cx, cy, r, color, inner=0.42, stroke=None, sw=0.1):
    """a five-pointed star centered at (cx, cy), outer radius r (its box: from cy - r to cy + 0.81 r)"""
    pts = [(cx + (r if k % 2 == 0 else inner * r) * math.sin(math.pi * k / 5),
            cy - (r if k % 2 == 0 else inner * r) * math.cos(math.pi * k / 5)) for k in range(10)]
    edge = f' stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round"' if stroke else ""
    return f'<polygon points="{" ".join(f"{a:.3f},{b:.3f}" for a, b in pts)}" fill="{color}"{edge}/>'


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
    lab = SZ["body"]                                            # whole points (CDB, Dec 8, 23:16)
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
    # CDB, Dec 8 (23:10): the period on the picture. The slip grows by a over the drawn arc, so the arc is one local
    # moiré period L = a/eps = aR/h0 (the stacking runs from AB back to AB): a double arrow under the inner layer
    from svgkit import arrowhead
    rl = R - 2.4
    pts = arc(rl, -half, half)
    ang0 = math.atan2(pts[1][1] - pts[0][1], pts[1][0] - pts[0][0])        # the tangents at the ends
    ang1 = math.atan2(pts[-1][1] - pts[-2][1], pts[-1][0] - pts[-2][0])
    h0_, (b0x, b0y) = arrowhead(*pts[0], ang0 + math.pi, "#000000", 1.0)
    h1_, (b1x, b1y) = arrowhead(*pts[-1], ang1, "#000000", 1.0)
    inner_pts = [(b0x, b0y)] + pts[2:-2] + [(b1x, b1y)]
    g += polyline(inner_pts, sw=0.3) + h0_ + h1_
    g += eq("L", x, cy - (rl - 2.6), lab, "c")[0]
    return g


def heterostrain(n=3):
    """CDB, Dec 8: the abstract's claim on a slide ("the arc of the outer layer is longer than that of the inner one by
    the interlayer distance times the bending angle. If the layers slip rather than stretch, this difference becomes a
    change of stacking. The curvature therefore acts as an effective heterostrain and produces a moiré pattern whose
    period scales with the local radius of curvature"). Left, a bent bilayer whose layers keep their spacing (one local
    moiré period of the slip, bent_bilayer); right, the heterostrain eps_ij = h0 d_i d_j hbar of the relaxed AB bilayer
    on the lattice of nanoholes (|eps|: the largest principal value, max(|eps_1|, |eps_2|), not the trace;
    tools/heterostrain_map.py: 2.3 % median, 3.4 % at most: local moiré periods a/|eps| of 11 and 7 nm, those of 1.3
    and 1.9 deg twists). CDB, Dec 8 (22:29 and 23:10): on a patterned substrate the superlattice has the substrate's
    period (20 nm here); the curvature varies within it, so L ~ a/|eps| is a local moiré period, about 10 nm, shorter
    than the substrate's period: the stacking runs through AB, BA and AA within each period (the stacking map of the
    question slide). The period L marked on the sketch; the headings and bullets plain; the box: the claim and L."""
    import heterostrain_map as hm
    xf = 40.0
    g = layer("bent bilayer", text(xf, 5.6, [("bent bilayer", "b"), (" (exaggerated)", "")], SZ["body"], anchor="middle")
              + bent_bilayer(xf, 16.0)
              + mixed(xf, 49.8, ["outer arc longer by ", ("$", r"h_0\,\Delta\alpha")], SZ["body"], "middle")[0]
              + text(xf, 53.6, "the slip grows along the bend", SZ["body"], anchor="middle"))
    x0, top = 95.0, 9.8                                        # the map (its frame at x0 + 0 .. S, top + M .. + S)
    xm = x0 + hm.S / 2
    yv = lambda v: top + hm.M + hm.S * (1 - v / hm.VMAX)
    xb = x0 + hm.S + hm.CBGAP
    yk = top + hm.M - 1.3                                      # the line above the map: the key and the bar's label
    bar = "".join(eq(f"{v:g}", xb + hm.CBW + 1.0, yv(v), SZ["label"], "w")[0] for v in hm.TICKS)
    bar += eq(r"|\epsilon|\;(\%)", xb + hm.CBW / 2 + 1.2, yk, SZ["label"], "bc")[0]
    comp = layer("computed", text(xm, 5.6, [("relaxed AB bilayer", "b"), (" on a lattice of nanoholes", "")], SZ["body"],
                                anchor="middle")
               + fig("bending-to-moire/heterostrain_map", x0, top, hm.WIDTH, anchor="nw") + bar
               + text(xm, yk, "dashed: hole rims", SZ["small"], anchor="middle")
               + mixed(xm, 49.8, [("$", r"|\epsilon|"), ": largest principal value of ",
                                  ("$", r"\epsilon_{ij}=h_0\,\partial_i\partial_j\bar h")], SZ["body"], "middle")[0]
               + mixed(xm, 53.6, [("$", r"\sim2\text{--}3\,\%"), ", like a twist of ", ("$", r"1\text{--}2^\circ")],
                       SZ["body"], "middle")[0])
    if n >= 2:                                                 # CDB, Dec 9 (01:05): steps: the bend;
        g += comp                                              # the map; the argument
    rows = [["a slope shifts the stacking by ", ("$", r"h_0\nabla\bar h"), ", as a relative displacement ",
             ("$", r"\bm u_2-\bm u_1"), " of the layers would"],
            ["so a curvature strains one layer against the other: ",
             ("$", r"\epsilon_{ij}=h_0\,\partial_i\partial_j\bar h\sim h_0/R"), ", symmetric (no twist)"]]
    if n >= 3:
        g += layer("argument", "".join(mixed(12.0, 64.6 + 6.8 * k, ["•  "] + r, SZ["body"])[0] for k, r in enumerate(rows)))
    # CDB, Dec 9 (00:26): no box, which only repeated the title
    save(f"heterostrain-{n}", g)


def make_all():
    for n in (1, 2, 3):
        question(n)
        heterostrain(n)


if __name__ == "__main__":
    make_all()

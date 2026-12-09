"""slides4.py: mock slides of part 4, "outlook: electronic properties and experiments" (started Dec 7, late).

- electrons: CDB's tight-binding model of graphene with smooth displacements (two-center, isotropic hopping, the lab
  frame), its valley-K continuum limit with the acoustic and optical pseudogauge fields and the deformation potential,
  an extension of the continuum model of Vafek and Kang (PRB 107, 075123 and 075408 (2023)); and the interlayer
  tunneling of the bilayer from the same model, with its out-of-plane expansion.
- tunneling: the moiré potential of the slip superlattice: the interlayer tunneling of the relaxed AB bilayer on the
  lattice of bumps (figures/outlook/tunneling_maps.svg, tools/tunneling_maps.py)."""
from slides import FG, cite, fig, figsize, save
from svgkit import C, CORNER, SZ, arrow, circle, columns, eq, keybox, layer, line, mixed, polyline, text, textwidth


def fit(expr, x, y, size, maxw, anchor="bc"):
    """an equation at font size `size`, a whole point smaller at a time if it would be wider than maxw (CDB, Dec 8,
    23:16: whole points), but not below the label size"""
    from svgkit import PT
    n = round(size / PT)
    while n > 6 and eq(expr, 0, 0, n * PT, anchor)[1] > maxw:
        n -= 1
    return eq(expr, x, y, n * PT, anchor)[0]


def curved_arrow(x1, y1, x2, y2, bulge, color="#000000", sw=0.25, head=0.75):
    """a double-headed arrow on a quadratic curve from (x1, y1) to (x2, y2), its middle pushed sideways by `bulge`
    (to the left of the direction of travel); returns (group, the curve's midpoint)"""
    import math
    from svgkit import arrowhead
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    L = math.hypot(x2 - x1, y2 - y1)
    nx, ny = (y2 - y1) / L, -(x2 - x1) / L
    qx, qy = mx + 2 * bulge * nx, my + 2 * bulge * ny          # control point: the curve's midpoint is bulge away
    h2, (b2x, b2y) = arrowhead(x2, y2, math.atan2(y2 - qy, x2 - qx), color, head)
    h1, (b1x, b1y) = arrowhead(x1, y1, math.atan2(y1 - qy, x1 - qx), color, head)
    g = (f'<path d="M{b1x:.3f} {b1y:.3f}Q{qx:.3f} {qy:.3f} {b2x:.3f} {b2y:.3f}" fill="none" stroke="{color}" '
         f'stroke-width="{sw}" stroke-linecap="butt"/>') + h1 + h2
    return g, (mx + bulge * nx, my + bulge * ny)


def pz(x, y, lobe=2.9, w=1.7, gap=0.25):
    """a p_z orbital at (x, y), along the lab z axis: two lobes of opposite sign (light above, gray below)"""
    up = (f'<ellipse cx="{x:.3f}" cy="{y - gap - lobe / 2:.3f}" rx="{w / 2:.3f}" ry="{lobe / 2:.3f}" fill="#f4f4f4" '
          f'stroke="#6e6e6e" stroke-width="0.15"/>')
    dn = (f'<ellipse cx="{x:.3f}" cy="{y + gap + lobe / 2:.3f}" rx="{w / 2:.3f}" ry="{lobe / 2:.3f}" fill="#c9c9c9" '
          f'stroke="#6e6e6e" stroke-width="0.15"/>')
    return up + dn


def tb_sketch(xc=42.0, ytop=9.4, half=0.49, Rt=59.5, gap=7.0, k=9, ra=0.62):
    """CDB, Dec 8 (17:23): the tight-binding model in real space, in the style of the talk's bilayer schematics (a
    clearer version of the deformations in Vafek and Kang's figure). CDB, Dec 8 (22:29): the bend of the local-stacking
    backup (two concentric arcs, layer 1 inside, layer 2 outside, atoms of both layers on common radii), the layers
    labeled; p_z orbitals in the lab frame on the atoms that hop: between the layers head to head at the top of the
    arch, V_pp_sigma; within layer 2 side by side, V_pp_pi (the bond tilts on the arch, so n_z is small, not zero);
    for one atom of layer 2 its reference position R on the flat layer (dashed), its in-plane displacement u (red) and
    its height h (blue), exaggerated; clearer arrowheads, labels clear of the arrows"""
    import math
    from slides2 import H_COLOR, U_COLOR
    cy = ytop + Rt                                                 # the center of the arcs, below
    P = lambda r, a: (xc + r * math.sin(a), cy - r * math.cos(a))
    arc = lambda r, a0, a1: [P(r, a0 + (a1 - a0) * i / 80) for i in range(81)]
    Rb = Rt - gap
    angs = [-half + 2 * half * i / (k - 1) for i in range(k)]
    g = polyline(arc(Rb, -half - 0.03, half + 0.03), color=C["bottom"], sw=0.4)
    g += polyline(arc(Rt, -half - 0.03, half + 0.03), color=C["top"], sw=0.4)
    lab = SZ["body"]                                               # whole points (CDB, Dec 8, 23:16)
    i_s, i_p = k // 2, (k // 2 + 2, k // 2 + 3)                    # sigma: the top of the arch; pi: two atoms right of it
    orbit = [P(Rt, angs[i_s]), P(Rb, angs[i_s]), P(Rt, angs[i_p[0]]), P(Rt, angs[i_p[1]])]
    g += "".join(pz(x, y) for x, y in orbit)
    g += "".join(circle(*P(Rb, a), ra, C["bottom"]) for a in angs) + "".join(circle(*P(Rt, a), ra, C["top"]) for a in angs)
    # the layers, named at their left ends
    g += eq(r"2", *(lambda q: (q[0] - 3.6, q[1] + 0.3))(P(Rt, -half)), lab, "c")[0]
    g += eq(r"1", *(lambda q: (q[0] - 3.6, q[1] + 0.3))(P(Rb, -half)), lab, "c")[0]
    # one atom of layer 2 with its displacements from the flat reference layer (exaggerated)
    xa, ya = P(Rt, angs[1])
    xR = xa - 4.2
    g += line(xR - 3.0, ytop, xa + 3.0, ytop, color="#b4b4b4", sw=0.22, dash="0.8,0.6")
    g += circle(xR, ytop, ra, "#ffffff", stroke="#7a7a7a", sw=0.2)
    g += arrow(xR + ra, ytop, xa, ytop, color=U_COLOR, sw=0.4, head=1.1)
    g += arrow(xa, ytop, xa, ya - ra - 0.1, color=H_COLOR, sw=0.4, head=1.1)
    g += eq(r"\bm R", xR - 1.5, ytop - 2.0, lab, "c")[0]
    g += eq(r"\bm u", (xR + xa) / 2 + 0.3, ytop - 2.0, lab, "c", color=U_COLOR)[0]
    g += eq(r"h", xa - 1.0, (ytop + ya) / 2 + 0.3, lab, "e", color=H_COLOR)[0]   # CDB, Dec 9: left of the arrow,
                                                                                    # clear of layer 2
    # V_pp_sigma: head to head, beside the lobes; V_pp_pi: side by side, above the upper lobes
    (xs, ys), (_, yb) = orbit[0], orbit[1]
    c2, m2 = curved_arrow(xs + 2.4, ys + 0.7, xs + 2.4, yb - 0.7, 1.5, sw=0.3, head=1.0)   # bulges right
    (x1, y1), (x2, y2) = orbit[2], orbit[3]
    c1, m1 = curved_arrow(x1 + 0.3, y1 - 4.0, x2 - 0.3, y2 - 4.0, 1.4, sw=0.3, head=1.0)
    g += c1 + c2
    g += eq(r"V_{pp\sigma}", max(m2[0], xs + 2.4) + 1.2, m2[1], lab, "w")[0]
    g += eq(r"V_{pp\pi}", m1[0] - 0.6, m1[1] - 2.2, lab, "c")[0]
    return g


def dirac_cones(cx, cy, r=7.0, sq=0.34, rc=1.3, hc=2.9):
    """the Brillouin zone of graphene in perspective, a Dirac cone at each corner (the low-energy regions of the
    continuum limit); K and K' at opposite corners"""
    import math
    pts = [(cx + r * math.cos(math.radians(a)), cy + sq * r * math.sin(math.radians(a))) for a in range(0, 360, 60)]
    cone = lambda x, y, d, fill: (f'<path d="M{x - rc:.3f} {y + d * hc:.3f}L{x:.3f} {y:.3f}L{x + rc:.3f} {y + d * hc:.3f}Z" '
                                  f'fill="{fill}" stroke="#000000" stroke-width="0.15" stroke-linejoin="round"/>'
                                  f'<ellipse cx="{x:.3f}" cy="{y + d * hc:.3f}" rx="{rc:.3f}" ry="{0.34 * rc:.3f}" '
                                  f'fill="{fill}" stroke="#000000" stroke-width="0.15"/>')
    order = sorted(range(6), key=lambda i: pts[i][1])               # back corners first
    g = "".join(cone(*pts[i], 1, "#c8c8c8") for i in order)        # valence cones, below the plane
    g += polyline(pts, color="#000000", sw=0.2, fill="#f2f2f2", closed=True, opacity=0.9)
    g += "".join(cone(*pts[i], -1, "#e4e4e4") for i in order)      # conduction cones
    lab = SZ["body"]
    g += eq(r"K", pts[0][0] + rc + 0.7, pts[0][1] + 0.5, lab, "w")[0]
    g += eq(r"K'", pts[3][0] - rc - 0.7, pts[3][1] + 0.5, lab, "e")[0]
    return g


def electrons(n):
    """CDB, Dec 8 (17:23): graphene only (the model rests on p_z orbitals), so the title "electronic theory of deformed
    bilayer graphene" (talk.tex). Top: the tight-binding model, a real-space sketch of the atoms, their displacements and
    the hoppings (left) and H_tb with its sum's indices (right). Below, split into intralayer and interlayer, side by
    side: the continuum limit (Dirac cones; valley K is in H_K) with one pseudogauge field in which the internal strain
    is built in, A = (1 - zeta) A_ac (CDB's preprint with F. Guinea and E. J. Mele, "Internal strain as phonon band
    geometry", in preparation, Eqs. (2), (13)-(17)), the citation by "phonon band geometry"; and the interlayer
    tunneling (h0 the interlayer distance, hbar the average height). Vafek and Kang (PRB 107, 075123 (2023)) in the
    bottom-left corner. CDB, Dec 8 (21:08): the Slater-Koster form of the hopping between p_z orbitals in the lab frame,
    t(d) = V_pp_pi (1 - n_z^2) + V_pp_sigma n_z^2 (the sketch shows the two); "atoms" for "sites", lower; the
    interlayer column as bullets with orders of magnitude: gamma1 ~ 0.4 eV, and to first order in the slope the
    tunneling is Bernal's at the shifted stacking phi + h0 grad hbar, so T_AA ~ i alpha1 (d_x + i d_y) hbar with
    alpha1 ~ (3/2) w K h0 = gamma1 K h0 / 2 ~ 1 eV (w = gamma1/3 the tunneling of each of the three K points, K = 4 pi/3a)."""
    cx, cw = columns(2, gutter=8)
    big, body = SZ["key"], SZ["body"]
    bul = lambda x, y, parts: mixed(x, y, ["•  "] + parts, body)[0]
    g = layer("sketch", tb_sketch())
    g += layer("tight-binding model",
               mixed(cx[1], 5.6, [("tight-binding model", "b"), " (", ("$", r"p_z"), " orbitals, lab frame)"], body, "middle")[0]
               + fit(r"H_{\rm tb}=\sum_{\bm R_\sigma,\bm R'_{\sigma'}}t(\bm r_\sigma-\bm r'_{\sigma'})\,"
                     r"c^\dagger_{\bm R_\sigma}c_{\bm R'_{\sigma'}}", cx[1], 13.2, big, cw)   # CDB, Dec 9: r holds h
               + mixed(cx[1], 22.6, ["Slater–Koster: ", ("$", r"t(\bm d)=V_{pp\pi}(d)\,(1-n_z^2)+V_{pp\sigma}(d)\,n_z^2")],
                       body, "middle")[0]
               + mixed(cx[1], 27.8, ["atoms at ", ("$", r"\bm r_\sigma=\bm R_\sigma+\bm u_\sigma(\bm r_\sigma)"
                                                       r"+h_\sigma(\bm r_\sigma)\,\hat{\bm z}")], body, "middle")[0])
    # CDB, Dec 8 (22:29): the two columns on common lines: headings; H_K and T_ss' on one baseline at one size (T
    # smaller than before), "Dirac Hamiltonian" under H_K; then the bullets on common rows, the T's of the Bernal and
    # slope rows aligned
    yh, ye, y1, dyr = 36.2, 46.8, 57.2, 5.4                         # headings; equations; first bullet row, spacing
    # (CDB, Dec 9, 09:40: both halves lower, away from the tight-binding block)
    ez = SZ["body"]                                                 # the size of the two equations (whole points)
    xb = cx[0] - cw / 2 + 1.0
    left = (text(cx[0], yh, [("intralayer", "b"), (" (continuum limit)", "")], body, anchor="middle")
            + dirac_cones(20.5, ye - 1.3)                   # CDB, Dec 9: its K at the height of H_K's math axis
            + fit(r"H_K=\hbar v_F\,\bm\sigma\cdot(-i\nabla+\bm A)+\Xi\,u_{ii}", 55.0, ye, big, 44.0)  # Dec 9: larger
            + text(55.0, ye + 4.4, "Dirac Hamiltonian", SZ["small"], anchor="middle")
            + bul(xb, y1, ["pseudogauge field with internal strain:"])
            + mixed(xb + textwidth("•  ", body), y1 + dyr, [("$", r"\bm A=(1-\zeta)\,\tfrac{\sqrt3\beta}{2a}(u_{yy}-u_{xx},2u_{xy})")], body)[0])
    t3, w3 = mixed(xb, y1 + 2 * dyr, ["•  ", ("$", r"\zeta\approx0.4"), ": set by phonon band geometry"], body)
    left += t3 + text(xb + w3 + 1.6, y1 + 2 * dyr, [("CDB", "b"), (", in preparation", "")], SZ["cite"], color=C["cite"])
    g += layer("intralayer", left)
    g += layer("Vafek and Kang", text(CORNER["xl"], CORNER["bottom"], [("O. Vafek and J. Kang, PRB ", ""), ("107", "b"),
                                                                       (", 075123 (2023)", "")], SZ["cite"],
                                      color=C["cite"]))      # the long title leaves no room in the header
    if n >= 2:
        xr0 = cx[1] - cw / 2 + 1.0
        xt = xr0 + max(textwidth(t, body) for t in ("•  Bernal:  ", "•  slope:  "))   # the T's on one left edge
        right = (text(cx[1], yh, [("interlayer tunneling", "b")], body, anchor="middle")
                 + fit(r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                       r"t\big(\bm y+[h_0+\bm y\cdot\nabla\bar h]\hat{\bm z}\big)", cx[1], ye, ez, cw)
                 + bul(xr0, y1, ["in-plane separation ", ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")])
                 + bul(xr0, y1 + dyr, ["Bernal:"])
                 + mixed(xt, y1 + dyr, [("$", r"T_{\rm BA}\simeq\gamma_1\approx0.4"), " eV"], body)[0]
                 + bul(xr0, y1 + 2 * dyr, ["slope:"])
                 + mixed(xt, y1 + 2 * dyr, [("$", r"T_{\rm AA}\simeq i\eta_1(\partial_x+i\partial_y)\bar h"), ",  ",
                                            ("$", r"\eta_1\approx\gamma_1Kh_0/2\sim1"), " eV"], body)[0]
                 + bul(xr0, y1 + 3 * dyr, ["to first order: Bernal tunneling at ", ("$", r"\bm\phi+h_0\nabla\bar h")]))
        g += layer("interlayer", right)
    save(f"electrons-{n}", g)


def tunneling(n=2):
    """CDB, Dec 8: the maps as |T|/gamma1, the panel titles as slide text at the label size, the color bar as tall as the
    panels; what the electrons see, and what to look for (a speculation). Second pass: the lattice of nanoholes (the
    bumps run turned upside down and rotated by 180 deg, tools/tunneling_maps.py), the color bar's label and numbers in
    LaTeX and larger, gamma1 ~ 0.4 eV in the bottom-right corner at the size of the label."""
    import tunneling_maps as tm
    x0 = 80 - tm.WIDTH / 2
    top = 11.2                                                  # the canvas; the panels start M below
    g = layer("system", text(80, 5.0, "AB bilayer graphene on a lattice of nanoholes (20 nm), relaxed", SZ["body"],
                             anchor="middle"))
    titles = [[("$", r"|T_{\rm BA}|")], [("$", r"|T_{\rm AB}|")], [("$", r"|T_{\rm AA}|")]]   # CDB, Dec 8: no "dimer"
    heads = "".join(mixed(x0 + tm.S / 2 + j * (tm.S + tm.G), top + tm.M - 1.8, t, SZ["body"], "middle")[0]
                    for j, t in enumerate(titles))
    xb = x0 + 3 * tm.S + 2 * tm.G + tm.CBGAP                    # the color bar: its numbers and label (LaTeX)
    yv = lambda v: top + tm.M + tm.S * (1 - v / tm.VMAX)
    bar = "".join(eq(f"{v:g}", xb + tm.CBW + 1.2, yv(v), SZ["label"], "w")[0] for v in tm.TICKS)
    bar += eq(r"|T|/\gamma_1", xb + tm.CBW / 2, top + tm.M - 1.8, SZ["body"], "bc")[0]
    g += layer("maps", fig("outlook/tunneling_maps", x0, top, tm.WIDTH, anchor="nw") + heads + bar)
    # CDB, Dec 8 (21:08): the box closer to the maps (the maps stay where they are); "include"; the citation of the
    # many-body perturbation theory marked by a star; the key of the maps' marks in the top-right corner
    if n >= 2:                                                  # CDB, Dec 9 (01:05): the maps, then the message
        g += layer("message", keybox(80, 60.2, [("slip superlattices", "b"), (": moiré physics without twist or mismatch, "
                                                                 "set by the substrate", "")])[0]
               + text(80, 67.6, "to look for: flat bands, valley-Hall networks at AB/BA walls, correlated states", SZ["label"],
                      anchor="middle")
               + text(80, 71.6, "include electron–electron interactions with many-body perturbation theory*", SZ["label"],
                      anchor="middle")
               + text(80, 75.2, [("*L. Peng, G. Vignale, and S. Adam, PRB ", ""), ("112", "b"), (", 075146 (2025)", "")],
                      SZ["cite"], anchor="middle", color=C["cite"]))
    g += layer("key", text(CORNER["x"], CORNER["top"], "dashed: hole rims;  labels: local stacking", SZ["small"],
                           anchor="end"))
    g += layer("gamma1", mixed(CORNER["x"], CORNER["bottom"], [("$", r"\gamma_1\sim0.4"), " eV"], SZ["body"], "end")[0])
    save(f"tunneling-{n}", g)


def summary(n=3, name=None):
    """CDB, Dec 8: mostly figures with the take-home messages, around the hinge; and the papers: CDB's work on
    relaxation and buckling (Al Ezzi et al. 2024, CDB et al. 2025 x 2, the moiré-buckling preprint, the periodically
    strained graphene network with Phong and Mele) and the straintronics papers (Ho et al. 2021, Tse-Ming
    Chen's group; Hsieh et al. 2026; the graphene nanoslide), and the slip-superlattice paper in preparation. Second pass: the hinge named below its box ("local stacking depends on the
    average slope", the slope in the red of its term), "slip superlattices" in bold, the heterobilayer paper in press in
    PRB, everything spread down to the footer."""
    from PIL import Image
    from svgkit import image
    from slides2 import HINGE, boxed
    g = layer("hinge", boxed(80, 6.6, HINGE) + _hinge_name(80, 13.4))

    def pic(png, cx, top, h):
        w0, h0 = Image.open(png).size
        w = h * w0 / h0
        return image(cx - w / 2, top, w, h, png), w

    xl, xr, dy0 = 38.0, 122.0, -1.8                          # CDB, Dec 8 (17:35): the panels higher, for the papers
    gl, wl = pic(FG / "suspended" / "view3d_ghbnsc_0.00_fixed.png", xl, 21.8 + dy0, 24.6)
    gr, wr = pic(FG / "title_slip_superlattice.png", xr, 20.6 + dy0, 27.0)
    arr = ("$", r"\,\boldsymbol\rightarrow\,")                # the arrow in LaTeX: Noto Sans has none
    left = (mixed(xl, 19.4 + dy0, [("moiré", "b"), arr, ("bending", "b")], SZ["body"], "middle")[0] + gl
            + text(xl, 50.0 + dy0, "free-standing moirés buckle:", SZ["body"], anchor="middle")
            + mixed(xl, 53.6 + dy0, ["bending is ", ("$", r"\sim40\times"), " cheaper than in-plane strain"], SZ["body"],
                    "middle")[0])
    right = (mixed(xr, 19.4 + dy0, [("bending", "b"), arr, ("moiré", "b")], SZ["body"], "middle")[0] + gr
             + text(xr, 50.0 + dy0, "curvature acts as a heterostrain:", SZ["body"], anchor="middle")
             + text(xr, 53.6 + dy0, [("slip superlattices", "i"), (", a moiré without twist", "")], SZ["body"], anchor="middle"))
    g += layer("moiré to bending", left)                    # CDB, Dec 8: the arrows are in the headings; (Dec 9,
    if n >= 2:                                              # 01:05) steps: moiré to bending; bending to moiré; the
        g += layer("bending to moiré", right)               # claim
    if n >= 3:
        g += layer("claim", text(80, 34.0 + dy0, [("a new moiré paradigm", "b")], SZ["key"], anchor="middle"))
    refs_l = [("M. M. Al Ezzi, ..., ", "PRL", "133", "266201 (2024)", True),       # CDB, Dec 8: say "analytical theory";
              ("", "PRB", "113", "L241402 (2026)", False),                         # the marginal-twist Letter (arXiv:2503.19162)
              ("", "PRB, in press; arXiv:2605.17805", None, None, False),          # heterobilayers (CDB: accepted in PRB)
              ("", "PRL", "134", "046404 (2025)", False),
              ("", "PRB", "107", "045405 (2023)", False)]
    notes_l = ["analytical theory, twisted moirés", "analytical theory, marginal twist", "analytical theory, heterobilayers",
               "elastic screening", "periodically strained graphene"]
    y0, dy = 62.6, 2.7                                       # CDB, Dec 8 (22:29): both blocks lower, by one amount;
                                                             # (23:32) back up halfway (60.6 before 22:29); Dec 9
                                                             # (13:36) a bit down again, halfway to 63.2
    col_l, col_r = 8.0, 88.0
    c = text(col_l, y0 - 3.6, [("relaxation and buckling in moirés", "b")], SZ["small"])      # CDB, Dec 9
    for k, ((pre, jo, vo, rest, mid_cdb), note) in enumerate(zip(refs_l, notes_l)):
        y = y0 + dy * k
        if mid_cdb:
            runs = [(pre, ""), ("CDB", "b"), (" et al., " + jo + " ", ""), (vo, "b"), (", " + rest, "")]
        elif vo:
            runs = [("CDB", "b"), (" et al., " + jo + " ", ""), (vo, "b"), (", " + rest, "")]
        else:
            runs = [("CDB", "b"), (" et al., " + jo, "")]
        c += text(col_l, y, note + ": ", SZ["cite"]) + text(col_l + 29.0, y, runs, SZ["cite"], color=C["cite"])
    refs_r = [("corrugated bilayer", [("S.-C. Ho et al., Nat. Electron. ", ""), ("4", "b"), (", 116 (2021)", "")]),
              ("frustrated magnetism", [("Y.-C. Hsieh, W.-H. Kao, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")]),
              ("graphene nanoslide", [("CDB", "b"), (", M.-H. Liu et al., PRB ", ""), ("113", "b"), (", L201403 (2026)", "")]),
              ("slip superlattices", [("CDB", "b"), (", L. Covaci, and T.-M. Chen, in preparation", "")])]
    c += text(col_r, y0 - 3.6, [("graphene straintronics", "b")], SZ["small"])
    # CDB, Dec 8 (23:33): not "with Tse-Ming Chen's group": Ho et al. (2021) is Chen's group without CDB, and the
    # nanoslide (CDB, M.-H. Liu, B. Partoens, L. Covaci) is not with Chen. What the four share is strain engineering of
    # graphene: a corrugated bilayer, strain-patterned graphene, a pseudogauge barrier ("a fundamental device for graphene
    # straintronics", the nanoslide's abstract) and slip superlattices; CDB is the third author of Hsieh et al.
    for k, (note, runs) in enumerate(refs_r):
        y = y0 + dy * k
        c += text(col_r, y, note + ": ", SZ["cite"]) + text(col_r + 20.0, y, runs, SZ["cite"], color=C["cite"])
    g += layer("papers", c)
    qs, qx, qy = 12.0, 142.0, 0.8                          # CDB, Dec 8: the public in-plane code, as an advertisement
    g += layer("code", qr_code(qx, qy, qs, "https://github.com/cdebeule/MoireRelax")
               + text(qx - 2.6, qy + 4.0, [("MoireRelax", "b")], SZ["body"], anchor="end")         # CDB, Dec 8 (22:29):
               + text(qx - 2.6, qy + 7.2, "fast Julia package for moiré relaxation", SZ["small"], anchor="end")
               + text(qx - 2.6, qy + 9.8, "work in progress", SZ["small"], anchor="end"))           # not "in-plane"
    save(name or f"summary-{n}", g)


def qr_code(x, y, size, data):
    """a QR code (segno, error correction M) as one vector path, its top-left corner at (x, y), size mm wide; the white
    quiet zone is the slide around it, so nothing may be drawn within 4 modules"""
    import segno
    m = segno.make(data, error="m", micro=False).matrix
    n, k = len(m), size / len(m)
    d = "".join(f"M{x + j * k:.3f} {y + i * k:.3f}h{k:.3f}v{k:.3f}h{-k:.3f}z"
                for i, row in enumerate(m) for j, v in enumerate(row) if v)
    return f'<path d="{d}" fill="#000000" shape-rendering="crispEdges"/>'


def _hinge_name(x, y):
    """the name of the hinge under its box, bold, centered: 'local stacking depends on the average slope', with the slope
    in the red of h0 grad hbar"""
    runs = [("stacking depends on the ", "b"), ("average slope", "b")]        # CDB, Dec 8 (17:35): no "local"
    w1, w2 = textwidth(runs[:1], SZ["body"]), textwidth(runs[1:], SZ["body"])
    x0 = x - (w1 + w2) / 2
    return text(x0, y, runs[:1], SZ["body"]) + text(x0 + w1, y, runs[1:], SZ["body"], color=C["slip"])


def make_all():
    for k in (1, 2):
        electrons(k)
    for n in (1, 2):
        tunneling(n)
    summary(3, name="summary")                              # CDB, Dec 9 (01:08): the summary at once


if __name__ == "__main__":
    make_all()

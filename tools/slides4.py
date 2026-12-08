"""slides4.py: mock slides of part 4, "outlook: electronic properties and experiments" (started Dec 7, late).

- electrons: CDB's tight-binding model of graphene with smooth displacements (two-center, isotropic hopping, the lab
  frame), its valley-K continuum limit with the acoustic and optical pseudogauge fields and the deformation potential,
  an extension of the continuum model of Vafek and Kang (PRB 107, 075123 and 075408 (2023)); and the interlayer
  tunneling of the bilayer from the same model, with its out-of-plane expansion.
- tunneling: the moiré potential of the slip superlattice: the interlayer tunneling of the relaxed AB bilayer on the
  lattice of bumps (figures/outlook/tunneling_maps.svg, tools/tunneling_maps.py)."""
from slides import FG, cite, fig, figsize, save
from svgkit import C, CORNER, SZ, arrow, columns, eq, keybox, layer, mixed, text, textwidth


def fit(expr, x, y, size, maxw, anchor="bc"):
    """an equation at font size `size`, smaller if it would be wider than maxw"""
    w = eq(expr, 0, 0, size, anchor)[1]
    return eq(expr, x, y, size * min(1.0, maxw / w), anchor)[0]


def electrons(n):
    """CDB, Dec 8 (second pass): the monolayer from CDB's preprint with F. Guinea and E. J. Mele ("Internal strain as
    phonon band geometry", in preparation, Eqs. (2), (13)-(17)): valley K, H_K = hbar v_F sigma.(-i grad + A) + Xi u_aa;
    the pseudogauge field has an acoustic (affine strain) part A^(0) = (beta/2a0)(u_yy - u_xx, 2u_xy), with the tilt in
    u_ab, and an optical part (beta/a0^2) z x (v + w grad h) (G and ZO modes); the internal relaxation fixes
    v + w grad h = -zeta v*, so A = (1 - zeta) A^(0), zeta ~ 0.4, while the deformation potential is not renormalized.
    The bilayer tunneling in the talk's notation: h0 the interlayer distance, hbar the mid-surface (was d and h). The
    model extends the continuum model of Vafek and Kang (PRB 107, 075123 (2023)), cited in the header."""
    cx, cw = columns(2, gutter=8)
    hd, big, body = SZ["key"], 2.8, SZ["body"]
    xb = cx[0] - cw / 2 + 1.0                                   # the bullets, left-aligned in the left column
    bul = lambda y, parts, size=SZ["body"]: mixed(xb, y, ["•  "] + parts, size)[0]
    left = (text(cx[0], 5.6, [("tight-binding model", "b"), (" (lab frame)", "")], hd, anchor="middle")
            + fit(r"H_{\rm tb}=\sum t\big[\bm r_\sigma-\bm r'_{\sigma'}+(h_\sigma-h'_{\sigma'})\hat{\bm z}\big]\,"
                  r"c^\dagger_{\bm R_\sigma}c_{\bm R'_{\sigma'}}", cx[0], 14.2, big, cw)
            + mixed(cx[0], 20.2, ["atoms at ", ("$", r"\bm r_\sigma=\bm R_\sigma+\bm u_\sigma(\bm r_\sigma)"), ", heights ",
                                  ("$", r"h_\sigma(\bm r_\sigma)"), ",  ", ("$", r"t(\bm x)=-t_0e^{-\beta(|\bm x|/a_0-1)}")],
                    SZ["label"], "middle")[0]
            + text(cx[0], 28.0, "continuum, valley K (x along zigzag):", body, anchor="middle")
            + fit(r"H_K=\hbar v_F\,\bm\sigma\cdot(-i\nabla+\bm A)+\Xi\,u_{aa}", cx[0], 35.0, big, cw)
            + bul(42.0, ["acoustic pseudogauge field ", ("$", r"\bm A_{\rm ac}=\tfrac{\beta}{2a_0}(u_{yy}-u_{xx},2u_{xy})")])
            + bul(47.6, ["optical pseudogauge field ", ("$", r"\bm A_{\rm op}=\tfrac{\beta}{a_0^2}\,\hat{\bm z}\times(\bm v+w\nabla h)")])
            + bul(53.2, ["internal strain: ", ("$", r"\bm A_{\rm op}=-\zeta\bm A_{\rm ac}"), ", so ",
                         ("$", r"\bm A=(1-\zeta)\bm A_{\rm ac}"), ",  ", ("$", r"\zeta\approx0.4")])
            + text(xb + 3.2, 56.9, "a renormalization set by the phonon band geometry", SZ["label"])
            + bul(62.0, ["deformation potential ", ("$", r"\Xi\,u_{aa}"), ": not renormalized"])
            + text(xb + 3.2, 66.0, [("CDB", "b"), (", in preparation", "")], SZ["cite"], color=C["cite"]))
    g = layer("monolayer", left)
    g += layer("extension", text(80, 71.4, "extends the continuum model of Vafek and Kang (in-plane deformations, "
                                           "interlayer distance) to bent layers", SZ["label"], anchor="middle"))
    if n >= 2:
        right = (text(cx[1], 5.6, [("bilayer", "b"), (": interlayer tunneling", "")], hd, anchor="middle")
                 + fit(r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                       r"t\big(\bm y+[h_0+\bm y\cdot\nabla\bar h]\hat{\bm z}\big)", cx[1], 14.2, big, cw)
                 + mixed(cx[1], 20.2, ["in-plane separation ", ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")],
                         SZ["label"], "middle")[0]
                 + mixed(cx[1], 28.0, ["pure out-of-plane, Bernal ", ("$", r"\bm\phi=a_0\hat{\bm y}"), ", to second order:"],
                         body, "middle")[0]
                 + fit(r"T_{\rm BA}\simeq\gamma_1+\alpha_3|\nabla\bar h|^2", cx[1], 35.0, big, cw)
                 + fit(r"T_{\rm AA}\simeq i\alpha_1(\partial_x\bar h+i\partial_y\bar h)+\alpha_2(\partial_x\bar h-i\partial_y\bar h)^2",
                       cx[1], 42.4, big, cw)
                 + mixed(cx[1], 51.4, ["to first order: Bernal tunneling at ", ("$", r"\bm\phi+h_0\nabla\bar h")],
                         body, "middle")[0]
                 + text(cx[1], 55.8, "stacking measured along the normal, again", SZ["label"], anchor="middle"))
        g += layer("bilayer", right)
    save(f"electrons-{n}", g)


def tunneling():
    """CDB, Dec 8: the maps as |T|/gamma1, the panel titles as slide text at the label size, the color bar as tall as the
    panels; what the electrons see, and what to look for (a speculation). Second pass: the lattice of nanoholes (the
    bumps run turned upside down and rotated by 180 deg, tools/tunneling_maps.py), the color bar's label and numbers in
    LaTeX and larger, gamma1 ~ 0.4 eV in the bottom-right corner at the size of the label."""
    import tunneling_maps as tm
    x0 = 80 - tm.WIDTH / 2
    top = 11.2                                                  # the canvas; the panels start M below
    g = layer("system", text(80, 5.0, "AB bilayer graphene on a lattice of nanoholes (20 nm), relaxed", SZ["body"],
                             anchor="middle"))
    titles = [[("$", r"|T_{\rm BA}|"), ": AB dimer"], [("$", r"|T_{\rm AB}|"), ": BA dimer"], [("$", r"|T_{\rm AA}|"), ": AA"]]
    heads = "".join(mixed(x0 + tm.S / 2 + j * (tm.S + tm.G), top + tm.M - 1.8, t, SZ["label"], "middle")[0]
                    for j, t in enumerate(titles))
    xb = x0 + 3 * tm.S + 2 * tm.G + tm.CBGAP                    # the color bar: its numbers and label (LaTeX)
    yv = lambda v: top + tm.M + tm.S * (1 - v / tm.VMAX)
    bar = "".join(eq(f"{v:g}", xb + tm.CBW + 1.2, yv(v), SZ["label"], "w")[0] for v in tm.TICKS)
    bar += eq(r"|T|/\gamma_1", xb + tm.CBW / 2, top + tm.M - 1.8, SZ["body"], "bc")[0]
    g += layer("maps", fig("outlook/tunneling_maps", x0, top, tm.WIDTH, anchor="nw") + heads + bar)
    g += layer("message", text(80, 57.6, "electrons see AB, BA and AA regions: a moiré potential", SZ["body"], anchor="middle")
               + keybox(80, 63.6, [("slip superlattices", "b"), (": moiré physics without twist or mismatch, set by the "
                                                                "substrate", "")])[0]
               + text(80, 69.6, "to look for: flat bands, valley-Hall networks at AB/BA walls, correlated states", SZ["label"],
                      anchor="middle")
               + text(80, 73.0, "correlations: many-body perturbation theory in the band basis, Hartree–Fock as a first test",
                      SZ["label"], anchor="middle"))
    g += layer("gamma1", mixed(CORNER["x"], CORNER["bottom"], [("$", r"\gamma_1\sim0.4"), " eV"], SZ["body"], "end")[0])
    save("tunneling", g)


def summary():
    """CDB, Dec 8: mostly figures with the take-home messages, around the hinge; and the papers: CDB's work on
    relaxation and buckling (Al Ezzi et al. 2024, CDB et al. 2025 x 2, the moiré-buckling preprint, the periodically
    strained graphene network with Phong and Mele) and the work with Tse-Ming Chen's group (Ho et al. 2021, Hsieh et al.
    2026, the graphene nanoslide), and the slip-superlattice paper in preparation. Second pass: the hinge named below its box ("local stacking depends on the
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

    xl, xr = 38.0, 122.0
    gl, wl = pic(FG / "suspended" / "view3d_ghbnsc_0.00_fixed.png", xl, 21.8, 24.6)
    gr, wr = pic(FG / "title_slip_superlattice.png", xr, 20.6, 27.0)
    left = (text(xl, 19.4, [("moiré → bending", "b")], SZ["body"], anchor="middle") + gl
            + text(xl, 50.0, "free-standing moirés buckle:", SZ["body"], anchor="middle")
            + text(xl, 53.6, "bending fixes the stacking ~40× cheaper", SZ["body"], anchor="middle"))
    right = (text(xr, 19.4, [("bending → moiré", "b")], SZ["body"], anchor="middle") + gr
             + text(xr, 50.0, "curvature acts as a heterostrain:", SZ["body"], anchor="middle")
             + text(xr, 53.6, [("slip superlattices", "i"), (", a moiré without twist", "")], SZ["body"], anchor="middle"))
    g += layer("two ways", left + right)                    # CDB, Dec 8: no arrow between them (the headings say it)
    refs_l = [("M. M. Al Ezzi, ..., ", "PRL", "133", "266201 (2024)", True),       # CDB, Dec 8: say "analytical theory";
              ("", "PRB", "113", "L241402 (2026)", False),                         # the marginal-twist Letter (arXiv:2503.19162)
              ("", "PRB, in press; arXiv:2605.17805", None, None, False),          # heterobilayers (CDB: accepted in PRB)
              ("", "PRL", "134", "046404 (2025)", False),
              ("", "PRB", "107", "045405 (2023)", False)]
    notes_l = ["analytical theory, twisted moirés", "analytical theory, marginal twist", "analytical theory, heterobilayers",
               "elastic screening", "periodically strained graphene"]
    y0, dy = 61.6, 2.5
    col_l, col_r = 8.0, 88.0
    c = text(col_l, y0 - 3.6, [("relaxation and buckling", "b")], SZ["small"])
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
              ("frustrated magnetism", [("Y.-C. Hsieh, ", ""), ("CDB", "b"), (" et al., arXiv:2609.31581 (2026)", "")]),
              ("graphene nanoslide", [("CDB", "b"), (", M.-H. Liu et al., PRB ", ""), ("113", "b"), (", L201403 (2026)", "")]),
              ("slip superlattices", [("CDB", "b"), (", L. Covaci, and T.-M. Chen, in preparation", "")])]
    c += text(col_r, y0 - 3.6, [("with Tse-Ming Chen's group (NCKU)", "b")], SZ["small"])
    for k, (note, runs) in enumerate(refs_r):
        y = y0 + dy * k
        c += text(col_r, y, note + ": ", SZ["cite"]) + text(col_r + 20.0, y, runs, SZ["cite"], color=C["cite"])
    g += layer("papers", c)
    save("summary", g)


def _hinge_name(x, y):
    """the name of the hinge under its box, bold, centered: 'local stacking depends on the average slope', with the slope
    in the red of h0 grad hbar"""
    runs = [("local stacking depends on the ", "b"), ("average slope", "b")]
    w1, w2 = textwidth(runs[:1], SZ["body"]), textwidth(runs[1:], SZ["body"])
    x0 = x - (w1 + w2) / 2
    return text(x0, y, runs[:1], SZ["body"]) + text(x0 + w1, y, runs[1:], SZ["body"], color=C["slip"])

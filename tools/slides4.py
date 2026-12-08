"""slides4.py: mock slides of part 4, "outlook: electronic properties and experiments" (started Dec 7, late).

- electrons: CDB's tight-binding model of graphene with smooth displacements (two-center, isotropic hopping, the lab
  frame), its valley-K continuum limit with the acoustic and optical pseudogauge fields and the deformation potential,
  an extension of the continuum model of Vafek and Kang (PRB 107, 075123 and 075408 (2023)); and the interlayer
  tunneling of the bilayer from the same model, with its out-of-plane expansion.
- tunneling: the moiré potential of the slip superlattice: the interlayer tunneling of the relaxed AB bilayer on the
  lattice of bumps (figures/outlook/tunneling_maps.svg, tools/tunneling_maps.py)."""
from slides import FG, cite, fig, figsize, save
from svgkit import C, SZ, arrow, columns, eq, keybox, layer, mixed, text


def fit(expr, x, y, size, maxw, anchor="bc"):
    """an equation at font size `size`, smaller if it would be wider than maxw"""
    w = eq(expr, 0, 0, size, anchor)[1]
    return eq(expr, x, y, size * min(1.0, maxw / w), anchor)[0]


def electrons(n):
    """CDB, Dec 8: spread over the slide, larger; one citation (Vafek and Kang, PRB 107, 075123): their continuum model
    has the in-plane deformations and the local interlayer distance [Eq. (15): the heights at the center of mass], not
    the slope of the layers"""
    cx, cw = columns(2, gutter=8)
    hd, big, body = SZ["key"], 2.8, SZ["body"]
    yl = [5.4, 15.0, 22.2, 31.0, 40.6, 49.0, 55.6]
    left = (text(cx[0], yl[0], [("tight-binding model", "b"), (" (lab frame)", "")], hd, anchor="middle")
            + fit(r"H_{\rm tb}=\sum t\big[\bm r_\sigma-\bm r'_{\sigma'}+(h_\sigma-h'_{\sigma'})\hat{\bm z}\big]\,"
                  r"c^\dagger_{\bm R_\sigma}c_{\bm R'_{\sigma'}}", cx[0], yl[1], big, cw)
            + mixed(cx[0], yl[2], ["atoms at ", ("$", r"\bm r_\sigma=\bm R_\sigma+\bm u_\sigma(\bm r_\sigma)"), ", heights ",
                                   ("$", r"h_\sigma(\bm r_\sigma)"), ",  ", ("$", r"t(\bm x)=-t_0e^{-\beta(|\bm x|/a_0-1)}")],
                    SZ["label"], "middle")[0]
            + text(cx[0], yl[3], "valley K, to first order in the strain:", body, anchor="middle")
            + fit(r"H=\sum_\tau\!\int\!\psi_\tau^\dagger\Big\{\hbar v_F\big[-i\nabla+\tfrac{\tau e}{\hbar}\bm A\big]"
                  r"\cdot(\tau\sigma_x,\sigma_y)+\alpha\,u_{ii}\Big\}\psi_\tau", cx[0], yl[4], big, cw)
            + fit(r"\bm A_{\rm ac}=\tfrac{\hbar\beta}{2ea_0}R(3\theta)\begin{pmatrix}u_{yy}-u_{xx}\\2u_{xy}\end{pmatrix},\quad"
                  r"\bm A_{\rm op}=\tfrac{\hbar\beta}{ea_0^2}\,\hat{\bm z}\times(\bm v+w\nabla h)", cx[0], yl[5], body, cw)
            + mixed(cx[0], yl[6], ["acoustic ", ("$", r"(\bm u,h)"), " and optical ", ("$", r"(\bm v,w)"),
                                   " sublattice fields"], SZ["label"], "middle")[0])
    g = layer("monolayer", left)
    g += layer("extension", mixed(80, 65.0, ["extends the continuum model of Vafek and Kang "
                                             "(in-plane deformations, interlayer distance) to bent layers"], body,
                                  "middle")[0]
               + cite(80, 68.8, "O. Vafek and J. Kang", "PRB", "107", "075123 (2023)", anchor="middle"))
    if n >= 2:
        yr = [5.4, 14.6, 29.0, 36.4, 43.8, 50.6, 55.8]
        right = (text(cx[1], yr[0], [("bilayer", "b"), (": interlayer tunneling", "")], hd, anchor="middle")
                 + fit(r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                       r"t\big(\bm y+[d+\bm y\cdot\nabla h]\hat{\bm z}\big)", cx[1], yr[1], big, cw)
                 + mixed(cx[1], yr[1] + 7.0, ["in-plane separation ", ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")],
                         SZ["label"], "middle")[0]
                 + mixed(cx[1], yr[2], ["pure out-of-plane, Bernal ", ("$", r"\bm\phi=a_0\hat{\bm y}"), ", to second order:"],
                         body, "middle")[0]
                 + fit(r"T_{\rm BA}\simeq\gamma_1+\alpha_3|\nabla h|^2", cx[1], yr[3], big, cw)
                 + fit(r"T_{\rm AA}\simeq i\alpha_1(\partial_xh+i\partial_yh)+\alpha_2(\partial_xh-i\partial_yh)^2", cx[1],
                       yr[4], big, cw)
                 + mixed(cx[1], yr[5], ["to first order: Bernal tunneling at ", ("$", r"\bm\phi+d\nabla h")],
                         body, "middle")[0]
                 + text(cx[1], yr[6], "stacking measured along the normal, again", SZ["label"], anchor="middle"))
        g += layer("bilayer", right)
    save(f"electrons-{n}", g)


def tunneling():
    """CDB, Dec 8: the maps as |T|/gamma1 (gamma1 ~ 0.4 eV, bottom right), the panel titles as slide text at the label
    size, the color bar as tall as the panels; what the electrons see, and what to look for (a speculation)"""
    import tunneling_maps as tm
    x0 = 80 - tm.WIDTH / 2
    top = 11.2                                                  # the canvas; the panels start M below
    g = layer("system", text(80, 5.0, "AB bilayer graphene on a lattice of bumps (20 nm), relaxed", SZ["body"],
                             anchor="middle"))
    titles = [[("$", r"|T_{\rm BA}|"), ": AB dimer"], [("$", r"|T_{\rm AB}|"), ": BA dimer"], [("$", r"|T_{\rm AA}|"), ": AA"]]
    heads = "".join(mixed(x0 + tm.S / 2 + j * (tm.S + tm.G), top + tm.M - 1.8, t, SZ["label"], "middle")[0]
                    for j, t in enumerate(titles))
    g += layer("maps", fig("outlook/tunneling_maps", x0, top, tm.WIDTH, anchor="nw") + heads)
    g += layer("message", text(80, 58.6, "electrons see AB, BA and AA regions: a moiré potential", SZ["body"], anchor="middle")
               + keybox(80, 65.2, [("slip superlattices", "b"), (": moiré physics without twist or mismatch, set by the "
                                                                "substrate", "")])[0]
               + text(80, 71.4, "to look for: flat bands, valley-Hall networks at AB/BA walls, pseudo-Landau levels",
                      SZ["small"], anchor="middle"))
    g += layer("gamma1", mixed(152.0, 58.6, [("$", r"\gamma_1\sim0.4"), " eV"], SZ["small"], "end")[0])
    save("tunneling", g)


def summary():
    """CDB, Dec 8: mostly figures with the take-home messages, around the hinge; and the papers: CDB's work on
    relaxation and buckling (Al Ezzi et al. 2024, CDB et al. 2025 x 2, the moiré-buckling preprint, the periodically
    strained graphene network with Phong and Mele) and the work with Tse-Ming Chen's group (Ho et al. 2021, Hsieh et al.
    2026, the graphene nanoslide), and [1]"""
    from PIL import Image
    from svgkit import image
    from slides2 import HINGE, boxed
    g = layer("hinge", boxed(80, 6.8, HINGE))

    def pic(png, cx, top, h):
        w0, h0 = Image.open(png).size
        w = h * w0 / h0
        return image(cx - w / 2, top, w, h, png), w

    xl, xr = 38.0, 122.0
    gl, wl = pic(FG / "suspended" / "view3d_ghbnsc_0.00_fixed.png", xl, 17.0, 24.0)
    gr, wr = pic(FG / "title_slip_superlattice.png", xr, 15.0, 28.0)
    left = (text(xl, 14.6, [("moiré → bending", "b")], SZ["body"], anchor="middle") + gl
            + text(xl, 45.4, "free-standing moirés buckle:", SZ["body"], anchor="middle")
            + text(xl, 49.0, "bending fixes the stacking ~40× cheaper", SZ["body"], anchor="middle"))
    right = (text(xr, 14.6, [("bending → moiré", "b")], SZ["body"], anchor="middle") + gr
             + text(xr, 45.4, "curvature shifts the stacking:", SZ["body"], anchor="middle")
             + text(xr, 49.0, "slip superlattices, a moiré without twist", SZ["body"], anchor="middle"))
    mid = (arrow(xl + wl / 2 + 2.0, 29.0, xr - wr / 2 - 2.0, 29.0, sw=0.35, head=1.4, both=True)
           + text(80, 27.4, "stacking along", SZ["label"], anchor="middle")
           + text(80, 33.2, "the normal", SZ["label"], anchor="middle"))
    g += layer("two ways", left + right + mid)
    refs_l = [("M. M. Al Ezzi, ..., ", "PRL", "133", "266201 (2024)", True),       # CDB, Dec 8: say "analytical theory";
              ("", "PRB", "113", "L241402 (2026)", False),                         # the marginal-twist Letter (arXiv:2503.19162)
              ("", "arXiv:2605.17805 (2026)", None, None, False),                  # heterobilayers (accepted in PRB)
              ("", "PRL", "134", "046404 (2025)", False),
              ("", "PRB", "107", "045405 (2023)", False)]
    notes_l = ["analytical theory, twisted moirés", "analytical theory, marginal twist", "analytical theory, heterobilayers",
               "elastic screening", "periodically strained graphene"]
    y0 = 56.6
    col_l, col_r = 8.0, 88.0
    c = text(col_l, y0 - 3.4, [("relaxation and buckling", "b")], SZ["small"])
    for k, ((pre, jo, vo, rest, mid_cdb), note) in enumerate(zip(refs_l, notes_l)):
        y = y0 + 2.5 * k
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
              ("slip superlattices", [("[1] ", ""), ("CDB", "b"), (", L. Covaci, and T.-M. Chen, in preparation", "")])]
    c += text(col_r, y0 - 3.4, [("with Tse-Ming Chen's group (NCKU)", "b")], SZ["small"])
    for k, (note, runs) in enumerate(refs_r):
        y = y0 + 2.5 * k
        c += text(col_r, y, note + ": ", SZ["cite"]) + text(col_r + 20.0, y, runs, SZ["cite"], color=C["cite"])
    g += layer("papers", c)
    save("summary", g)


def make_all():
    for k in (1, 2):
        electrons(k)
    tunneling()
    summary()


if __name__ == "__main__":
    make_all()

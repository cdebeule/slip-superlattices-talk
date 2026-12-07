"""slides4.py: mock slides of part 4, "outlook: electronic properties and experiments" (started Dec 7, late).

- electrons: CDB's tight-binding model of graphene with smooth displacements (two-center, isotropic hopping, the lab
  frame), its valley-K continuum limit with the acoustic and optical pseudogauge fields and the deformation potential,
  an extension of the continuum model of Vafek and Kang (PRB 107, 075123 and 075408 (2023)); and the interlayer
  tunneling of the bilayer from the same model, with its out-of-plane expansion.
- tunneling: the moiré potential of the slip superlattice: the interlayer tunneling of the relaxed AB bilayer on the
  lattice of bumps (figures/outlook/tunneling_maps.svg, tools/tunneling_maps.py)."""
from slides import cite, fig, figsize, save
from svgkit import C, SZ, columns, eq, keybox, layer, mixed, text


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
                                   " fields of the two sublattices"], SZ["label"], "middle")[0])
    g = layer("monolayer", left)
    g += layer("extension", mixed(80, 65.0, ["an extension of the continuum model of Vafek and Kang "
                                             "(in-plane deformations, interlayer distance) to bent layers"], body,
                                  "middle")[0]
               + cite(80, 68.8, "O. Vafek and J. Kang", "PRB", "107", "075123 (2023)", anchor="middle"))
    if n >= 2:
        yr = [5.4, 14.6, 29.0, 36.4, 43.8, 50.6, 55.8]
        right = (text(cx[1], yr[0], [("bilayer", "b"), (": the interlayer tunneling", "")], hd, anchor="middle")
                 + fit(r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                       r"t\big(\bm y+[d+\bm y\cdot\nabla h]\hat{\bm z}\big)", cx[1], yr[1], big, cw)
                 + mixed(cx[1], yr[1] + 7.0, ["in-plane separation ", ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")],
                         SZ["label"], "middle")[0]
                 + mixed(cx[1], yr[2], ["pure out-of-plane, Bernal ", ("$", r"\bm\phi=a_0\hat{\bm y}"), ", to second order:"],
                         body, "middle")[0]
                 + fit(r"T_{\rm BA}\simeq\gamma_1+\alpha_3|\nabla h|^2", cx[1], yr[3], big, cw)
                 + fit(r"T_{\rm AA}\simeq i\alpha_1(\partial_xh+i\partial_yh)+\alpha_2(\partial_xh-i\partial_yh)^2", cx[1],
                       yr[4], big, cw)
                 + mixed(cx[1], yr[5], ["to first order: the Bernal tunneling at ", ("$", r"\bm\phi+d\nabla h")],
                         body, "middle")[0]
                 + text(cx[1], yr[6], "the stacking measured along the normal, again", SZ["label"], anchor="middle"))
        g += layer("bilayer", right)
    save(f"electrons-{n}", g)


def tunneling():
    """CDB, Dec 8: smaller panel titles (slide text, at the label size), the color bar as tall as the panels
    (tools/tunneling_maps.py lays the canvas out exactly), and a short message instead of the technical lines"""
    import tunneling_maps as tm
    x0 = 80 - tm.WIDTH / 2
    top = 12.4                                                  # the canvas; the panels start M below
    g = layer("system", text(80, 5.2, "AB bilayer graphene on a lattice of bumps (20 nm), relaxed", SZ["body"],
                             anchor="middle"))
    titles = [[("$", r"|T_{\rm BA}|"), ": the AB dimer"], [("$", r"|T_{\rm AB}|"), ": the BA dimer"],
              [("$", r"|T_{\rm AA}|"), ": AA"]]
    heads = "".join(mixed(x0 + tm.S / 2 + j * (tm.S + tm.G), top + tm.M - 1.8, t, SZ["label"], "middle")[0]
                    for j, t in enumerate(titles))
    g += layer("maps", fig("outlook/tunneling_maps", x0, top, tm.WIDTH, anchor="nw") + heads)
    g += layer("message", keybox(80, 63.0, [("moiré potential", "b"), (": the electrons see AB, BA and AA regions", "")])[0])
    save("tunneling", g)


def make_all():
    for k in (1, 2):
        electrons(k)
    tunneling()


if __name__ == "__main__":
    make_all()

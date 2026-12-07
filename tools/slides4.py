"""slides4.py: mock slides of part 4, "outlook: electronic properties and experiments" (started Dec 7, late).

- electrons: CDB's tight-binding model of graphene with smooth displacements (two-center, isotropic hopping, the lab
  frame), its valley-K continuum limit with the acoustic and optical pseudogauge fields and the deformation potential,
  an extension of the continuum model of Vafek and Kang (PRB 107, 075123 and 075408 (2023)); and the interlayer
  tunneling of the bilayer from the same model, with its out-of-plane expansion.
- tunneling: the moiré potential of the slip superlattice: the interlayer tunneling of the relaxed AB bilayer on the
  lattice of bumps (figures/outlook/tunneling_maps.svg, tools/tunneling_maps.py)."""
from slides import cite, fig, figsize, save
from svgkit import C, SZ, columns, eq, layer, mixed, text


def electrons(n):
    cx, cw = columns(2, gutter=8)
    # left: the monolayer
    yl = [5.0, 13.0, 19.6, 27.6, 36.4, 43.4, 50.4]
    left = (text(cx[0], yl[0], [("tight-binding model", "b"), (" (lab frame)", "")], SZ["body"], anchor="middle")
            + eq(r"H_{\rm tb}=\sum t\big[\bm r_\sigma-\bm r'_{\sigma'}+(h_\sigma-h'_{\sigma'})\hat{\bm z}\big]\,"
                 r"c^\dagger_{\bm R_\sigma}c_{\bm R'_{\sigma'}}", cx[0], yl[1], SZ["body"], "bc")[0]
            + mixed(cx[0], yl[2], ["atoms at ", ("$", r"\bm r_\sigma=\bm R_\sigma+\bm u_\sigma(\bm r_\sigma)"), ", heights ",
                                   ("$", r"h_\sigma(\bm r_\sigma)"), ",  ", ("$", r"t(\bm x)=-t_0e^{-\beta(|\bm x|/a_0-1)}")],
                    SZ["label"], "middle")[0]
            + text(cx[0], yl[3], "valley K, to first order in the strain:", SZ["label"], anchor="middle")
            + eq(r"H=\sum_\tau\!\int\!\psi_\tau^\dagger\Big\{\hbar v_F\big[-i\nabla+\tfrac{\tau e}{\hbar}\bm A\big]"
                 r"\cdot(\tau\sigma_x,\sigma_y)+\alpha\,u_{ii}\Big\}\psi_\tau", cx[0], yl[4], SZ["body"], "bc")[0]
            + eq(r"\bm A_{\rm ac}=\tfrac{\hbar\beta}{2ea_0}R(3\theta)\begin{pmatrix}u_{yy}-u_{xx}\\2u_{xy}\end{pmatrix},\quad"
                 r"\bm A_{\rm op}=\tfrac{\hbar\beta}{ea_0^2}\,\hat{\bm z}\times(\bm v+w\nabla h)", cx[0], yl[5], SZ["label"], "bc")[0]
            + mixed(cx[0], yl[6], ["acoustic ", ("$", r"(\bm u,h)"), " and optical ", ("$", r"(\bm v,w)"),
                                   " fields of the two sublattices"], SZ["small"], "middle")[0])
    g = layer("monolayer", left)
    g += layer("extension", mixed(cx[0], 57.6, ["an extension of the continuum model of Vafek and Kang"], SZ["label"],
                                  "middle")[0]
               + cite(cx[0], 61.0, "O. Vafek and J. Kang", "PRB", "107", "075123 (2023)", anchor="middle")
               + cite(cx[0], 63.6, "J. Kang and O. Vafek", "PRB", "107", "075408 (2023)", anchor="middle"))
    if n >= 2:
        yr = [5.0, 13.0, 21.6, 29.2, 36.0, 43.0, 50.4]
        right = (text(cx[1], yr[0], [("bilayer", "b"), (": the interlayer tunneling", "")], SZ["body"], anchor="middle")
                 + eq(r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                      r"t\big(\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi+[d+\bm y\cdot\nabla h]\hat{\bm z}\big)", cx[1], yr[1],
                      SZ["label"], "bc")[0]
                 + mixed(cx[1], yr[2], ["pure out-of-plane, Bernal ", ("$", r"\bm\phi=a_0\hat{\bm y}"), ", to second order:"],
                         SZ["label"], "middle")[0]
                 + eq(r"T_{\rm BA}\simeq\gamma_1+\alpha_3|\nabla h|^2", cx[1], yr[3], SZ["body"], "bc")[0]
                 + eq(r"T_{\rm AA}\simeq i\alpha_1(\partial_xh+i\partial_yh)+\alpha_2(\partial_xh-i\partial_yh)^2", cx[1],
                      yr[4], SZ["body"], "bc")[0]
                 + mixed(cx[1], yr[5], ["to first order: the Bernal tunneling at ", ("$", r"\bm\phi+d\nabla h")],
                         SZ["label"], "middle")[0]
                 + text(cx[1], yr[6], "the stacking measured along the normal, again", SZ["small"], anchor="middle"))
        g += layer("bilayer", right)
    save(f"electrons-{n}", g)


def tunneling():
    w, h = figsize("outlook/tunneling_maps", 124)
    g = layer("maps", fig("outlook/tunneling_maps", 80, 7.0, 124)
              + mixed(80, 5.0, ["AB bilayer graphene on a lattice of bumps (20 nm, 6 Å rms), relaxed: the tunneling at the local "
                                "stacking ", ("$", r"\bm\phi(\bm r)"), " and distance ", ("$", r"d(\bm r)")], SZ["label"],
                      "middle")[0])
    y = 7.0 + h + 5.0
    g += layer("message", mixed(80, y, ["the electrons see the slip superlattice: AB, BA and AA regions"], SZ["body"],
                                "middle")[0]
               + mixed(80, y + 5.0, ["tight-binding hopping of the monolayer model between the layers ", ("$", r"(\beta=3)"),
                                     ", normalized to its AB value"], SZ["small"], "middle")[0])
    save("tunneling", g)


def make_all():
    for k in (1, 2):
        electrons(k)
    tunneling()


if __name__ == "__main__":
    make_all()

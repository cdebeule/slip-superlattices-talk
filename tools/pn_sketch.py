"""the classical Peierls-Nabarro dislocation, as a sketch for the talk (CDB, Dec 9, 13:59: "make a sketch of the half
crystals and the dislocation").

Drawn from the textbook model (Peierls 1940, Nabarro 1947; the originals not read here): two elastic half-crystals of a
simple cubic lattice (spacing b = d) joined across the glide plane, an edge dislocation with its extra half-plane in the
upper one, and the misfit spread over the glide plane as phi(x) = b/2 - (b/pi) arctan(x/zeta), zeta = d/2(1 - nu).

The atoms sit where the continuum field puts them: the Volterra field of the edge dislocation smeared over the glide
plane by the Lorentzian dislocation density of that disregistry, which is the Volterra field with y -> y + zeta sign(y)
in its harmonic parts (checked against the numerical convolution, Dec 9). Each half-crystal's rows are drawn d/2 + k d
from the glide plane, with the field taken k d into that half-crystal (the rows next to the glide plane are its
surfaces, as in the model). Upper atoms at x = m b, lower at (j + 1/2) b, the halves shifted by -b/4 and +b/4: the
extra half-plane is at x = 0 and the picture is mirror symmetric; far left the halves have slipped by b, far right not.

Run: TEXMFHOME=/tmp/nototexmf python3 tools/pn_sketch.py   (writes figures/pn_dislocation.svg)
"""
import math
import pathlib

from svgkit import C, SZ, arrow, circle, document, eq, line, mixed, polyline, rect, text, textwidth

NU = 1 / 3
ZETA = 1 / (2 * (1 - NU))                                   # zeta = d/2(1 - nu), in units of d = b


def pn_field(x, yf, side, zeta=ZETA, nu=NU):
    """(ux, uy) of the Peierls-Nabarro edge dislocation (b = 1) at x, a depth yf >= 0 into the half-crystal side = +1
    (upper) or -1 (lower); yf = 0 is that half-crystal's surface on the glide plane"""
    y = side * yf
    yt = y + side * zeta
    r2 = x * x + yt * yt
    ux = (math.atan2(yt, x) + x * y / (2 * (1 - nu) * r2)) / (2 * math.pi)
    uy = -((1 - 2 * nu) / (4 * (1 - nu)) * math.log(r2) + (1 - 2 * y * yt / r2) / (4 * (1 - nu))) / (2 * math.pi)
    return ux, uy


def lattice(M=6, nrow=4):
    """atom positions in units of b, glide plane at y = 0, y up: {(side, column, row): (x, y)}"""
    pos = {}
    for k in range(nrow):
        for m in range(-M, M + 1):                          # the upper half-crystal: one column more
            ux, uy = pn_field(m, k, +1)
            pos[+1, m, k] = (m + ux - 0.25, 0.5 + k + uy)
        for j in range(-M, M):
            xr = j + 0.5
            ux, uy = pn_field(xr, k, -1)
            pos[-1, j, k] = (xr + ux + 0.25, -(0.5 + k) + uy)
    y0 = sum(pos[s, c, 0][1] for s, c in ((+1, -M), (+1, M), (-1, -M), (-1, M - 1))) / 4   # the rows' ends
    return {key: (x, y - y0) for key, (x, y) in pos.items()}                               # at their own height


def sketch(xl, yc, k=1.0, fl=SZ["label"], M=6, nrow=4):
    """the half-crystals with the dislocation, the glide plane at y = yc, the lattice's left end at xl (mm); then the
    disregistry to the right. k scales the drawing (2.5 k mm per b), fl is the labels' size (math one point larger).
    Returns (svg, (left, top, right, bottom)): the extent, for the layout"""
    s, ra, w = 2.5 * k, 0.42 * k, k ** 0.5                 # mm per b, atom radius, the strokes' scale
    u = fl / SZ["label"]                                    # the text's scale
    pos = lattice(M, nrow)
    xs = [p[0] for p in pos.values()]
    X = lambda x: xl + s * (x - min(xs))
    Y = lambda y: yc - s * y
    ext = 0.5                                               # the planes and rows go on (in units of b)
    g = ""
    for side in (+1, -1):                                   # a light tint: two separate bodies
        y_in, y_out = 0.5 - 0.22, 0.5 + nrow - 1 + ext
        g += rect(X(min(xs)) - s * ext, min(Y(side * y_in), Y(side * y_out)), s * (max(xs) - min(xs) + 2 * ext),
                  s * (y_out - y_in), stroke="none", fill="#f2f2f2")
    for side, cols, col in ((+1, range(-M, M + 1), C["top"]), (-1, range(-M, M), C["bottom"])):
        for c in cols:                                      # the lattice planes normal to b
            pts = [pos[side, c, j] for j in range(nrow)]
            (xa, ya), (xb, yb) = pts[-2], pts[-1]
            pts.append((xb + ext * (xb - xa), yb + ext * (yb - ya)))
            extra = side == +1 and c == 0
            g += polyline([(X(x), Y(y)) for x, y in pts], color="#000000" if extra else "#c4c4c4",
                          sw=(0.3 if extra else 0.15) * w)
        for j in range(nrow):                               # the rows
            pts = [pos[side, c, j] for c in cols]
            (xa, ya), (xb, yb) = pts[0], pts[1]
            (xc, yc_), (xd, yd) = pts[-2], pts[-1]
            pts = [(xa - ext * (xb - xa), ya - ext * (yb - ya))] + pts + [(xd + ext * (xd - xc), yd + ext * (yd - yc_))]
            g += polyline([(X(x), Y(y)) for x, y in pts], color="#c4c4c4", sw=0.15 * w)
        g += "".join(circle(X(pos[side, c, j][0]), Y(pos[side, c, j][1]), ra, "#ffffff", stroke=col, sw=0.18 * w)
                     for c in cols for j in range(nrow))
    xL, xR = X(min(xs)) - s * ext, X(max(xs)) + s * ext
    g += line(xL - 1.0 * k, yc, xR + 1.0 * k, yc, color=C["slip"], sw=0.25 * w,
              dash=f"{0.9 * w:.2f},{0.6 * w:.2f}")         # the glide plane
    x0 = X(0.0)                                             # the dislocation: x = 0 of the field, the symbol's stem
    g += line(x0 - 0.75 * k, yc, x0 + 0.75 * k, yc, color=C["slip"], sw=0.35 * w, cap="butt")   # toward the extra
    g += line(x0, yc, x0, yc - 0.62 * k, color=C["slip"], sw=0.35 * w, cap="butt")             # half-plane
    xt = xL - 2.0 * u                                       # the names, right-aligned left of the drawing
    ymid = lambda side: Y(side * (0.5 + (nrow - 1) / 2)) + 0.36 * fl
    g += text(xt, ymid(+1), "elastic half-crystal", fl, anchor="end")
    g += text(xt, ymid(-1), "elastic half-crystal", fl, anchor="end")
    g += text(xt, yc + 0.36 * fl, [("glide plane", "")], fl, anchor="end", color=C["slip"])
    # d: across the glide plane, right of the rows; b: above the top row's last two atoms, to the right as d
    (xa, ya), (xb, yb) = pos[+1, M, 0], pos[-1, M - 1, 0]
    xdx = xR + 1.6 * k
    g += arrow(xdx, Y(ya), xdx, Y(yb), sw=0.2 * w, head=0.7 * w, both=True)
    g += eq("d", xdx + 0.8 * u, yc, fl, "w")[0]
    (x1, y1), (x2, y2) = pos[+1, M - 1, nrow - 1], pos[+1, M, nrow - 1]
    yba = Y(max(y1, y2)) - s * ext - 0.9 * k
    g += arrow(X(x1), yba, X(x2), yba, sw=0.2 * w, head=0.7 * w, both=True)
    g += eq("b", X(x2) + 0.8 * u, yba, fl, "w")[0]
    # the disregistry, at the lattice's scale in x
    xp, wp, hp = xdx + 0.8 * u + 3.0 * u + 4.0 * k, s * (2 * M), 9.0 * k
    yb0, yb1 = yc + 2.6 * k, yc + 2.6 * k - hp              # phi = 0 and phi = b
    P = lambda x, f: (xp + wp / 2 + s * x, yb0 - hp * f)
    g += line(xp, yb0, xp + wp, yb0, color="#000000", sw=0.2 * w)
    g += line(xp, yb1, xp + wp, yb1, color="#a0a0a0", sw=0.15 * w, dash=f"{0.6 * w:.2f},{0.45 * w:.2f}")
    g += line(xp, yb0 + 0.5 * k, xp, yb1 - 0.5 * k, color="#000000", sw=0.2 * w)
    g += eq("0", xp - 0.8 * u, yb0, fl, "e")[0] + eq("b", xp - 0.8 * u, yb1, fl, "e")[0]
    g += eq("x", xp + wp + 0.8 * u, yb0, fl, "w")[0]
    curve = [P(x, math.atan2(ZETA, x) / math.pi) for x in (-M + 2 * M * i / 200 for i in range(201))]
    g += polyline(curve, color=C["slip"], sw=0.4 * w)
    ya2 = yb0 + 1.6 * k                                     # the core: 2 zeta
    for sgn in (-1, 1):
        xa_, ya_ = P(sgn * ZETA, math.atan2(ZETA, sgn * ZETA) / math.pi)
        g += line(xa_, ya_, xa_, ya2 + 0.4 * k, color="#a0a0a0", sw=0.15 * w, dash=f"{0.5 * w:.2f},{0.4 * w:.2f}")
    g += arrow(P(-ZETA, 0)[0], ya2, P(ZETA, 0)[0], ya2, sw=0.2 * w, head=0.6 * w, both=True)
    g += eq(r"2\zeta", P(ZETA, 0)[0] + 0.8 * u, ya2, fl, "w")[0]
    g += text(xp + wp / 2, yb1 - 2.2 * u, [("disregistry", "b")], fl, anchor="middle")
    yf = ya2 + 4.8 * u
    f, wf = mixed(xp + wp / 2, yf, [("$", r"\phi(x)=\tfrac b2-\tfrac b\pi\arctan\tfrac x\zeta"), ",  ",
                                    ("$", r"\zeta=\tfrac{d}{2(1-\nu)}")], fl, "middle")
    g += f
    left = xt - textwidth("elastic half-crystal", fl)
    right = max(xp + wp + 0.8 * u + 2.0 * u, xp + wp / 2 + wf / 2)
    top = min(yba - 1.6 * u, yb1 - 2.2 * u - 0.75 * fl)
    bottom = max(Y(-(0.5 + nrow - 1 + ext)), yf + 1.4 * u)
    return g, (left, top, right, bottom)


def main():
    fl = SZ["label"]
    xl = 3.0 + textwidth("elastic half-crystal", fl) + 2.0 + 2.5 * 0.5
    body, (left, top, right, bottom) = sketch(xl, 13.4)
    out = pathlib.Path(__file__).resolve().parent.parent / "figures" / "pn_dislocation.svg"
    out.write_text(document(body, round(right + 1.0, 1), 27.0, "pn_dislocation", 0.0))
    print(out, round(right + 1.0, 1), [round(v, 1) for v in (left, top, right, bottom)])


if __name__ == "__main__":
    main()

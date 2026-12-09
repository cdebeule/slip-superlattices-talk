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


def sketch(xl, yc, s=2.5, M=6, nrow=4, ra=0.42):
    """the half-crystals with the dislocation, the glide plane at y = yc, the lattice's left end at xl (mm); then the
    disregistry to the right. Returns (svg, right edge)"""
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
            pts = [pos[side, c, k] for k in range(nrow)]
            (xa, ya), (xb, yb) = pts[-2], pts[-1]
            pts.append((xb + ext * (xb - xa), yb + ext * (yb - ya)))
            extra = side == +1 and c == 0
            g += polyline([(X(x), Y(y)) for x, y in pts], color="#000000" if extra else "#c4c4c4",
                          sw=0.3 if extra else 0.15)
        for k in range(nrow):                               # the rows
            pts = [pos[side, c, k] for c in cols]
            (xa, ya), (xb, yb) = pts[0], pts[1]
            (xc, yc_), (xd, yd) = pts[-2], pts[-1]
            pts = [(xa - ext * (xb - xa), ya - ext * (yb - ya))] + pts + [(xd + ext * (xd - xc), yd + ext * (yd - yc_))]
            g += polyline([(X(x), Y(y)) for x, y in pts], color="#c4c4c4", sw=0.15)
        g += "".join(circle(X(pos[side, c, k][0]), Y(pos[side, c, k][1]), ra, "#ffffff", stroke=col, sw=0.18)
                     for c in cols for k in range(nrow))
    xL, xR = X(min(xs)) - s * ext, X(max(xs)) + s * ext
    g += line(xL - 1.0, yc, xR + 1.0, yc, color=C["slip"], sw=0.25, dash="0.9,0.6")   # the glide plane
    x0 = X(0.0)                                             # the dislocation: x = 0 of the field
    g += line(x0 - 0.75, yc, x0 + 0.75, yc, color=C["slip"], sw=0.35, cap="butt")      # the symbol, its stem toward
    g += line(x0, yc, x0, yc - 0.62, color=C["slip"], sw=0.35, cap="butt")             # the extra half-plane
    fl = SZ["label"]
    xt = xL - 2.0                                           # the names, right-aligned left of the drawing
    ymid = lambda side: Y(side * (0.5 + (nrow - 1) / 2)) + 0.36 * fl
    g += text(xt, ymid(+1), "elastic half-crystal", fl, anchor="end")
    g += text(xt, ymid(-1), "elastic half-crystal", fl, anchor="end")
    g += text(xt, yc + 0.36 * fl, [("glide plane", "")], fl, anchor="end", color=C["slip"])
    # d: across the glide plane, right of the rows; b: between the top row's last two atoms
    (xa, ya), (xb, yb) = pos[+1, M, 0], pos[-1, M - 1, 0]
    xdx = xR + 1.6
    g += arrow(xdx, Y(ya), xdx, Y(yb), sw=0.2, head=0.7, both=True)
    g += eq("d", xdx + 0.8, yc, fl, "w")[0]
    (x1, y1), (x2, y2) = pos[+1, M - 1, nrow - 1], pos[+1, M, nrow - 1]
    yba = Y(max(y1, y2)) - s * ext - 0.9                    # above the planes' ends, b to its right as d
    g += arrow(X(x1), yba, X(x2), yba, sw=0.2, head=0.7, both=True)
    g += eq("b", X(x2) + 0.8, yba, fl, "w")[0]
    # the disregistry, at the lattice's scale in x
    xp, wp, hp = xdx + 9.0, s * (2 * M), 9.0
    yb0, yb1 = yc + 2.6, yc + 2.6 - hp                      # phi = 0 and phi = b
    P = lambda x, f: (xp + wp / 2 + s * x, yb0 - hp * f)
    g += line(xp, yb0, xp + wp, yb0, color="#000000", sw=0.2)
    g += line(xp, yb1, xp + wp, yb1, color="#a0a0a0", sw=0.15, dash="0.6,0.45")
    g += line(xp, yb0 + 0.5, xp, yb1 - 0.5, color="#000000", sw=0.2)
    g += eq("0", xp - 0.8, yb0, fl, "e")[0] + eq("b", xp - 0.8, yb1, fl, "e")[0]
    g += eq("x", xp + wp + 0.8, yb0, fl, "w")[0]
    curve = [P(x, math.atan2(ZETA, x) / math.pi) for x in (-M + 2 * M * i / 200 for i in range(201))]
    g += polyline(curve, color=C["slip"], sw=0.4)
    for sgn in (-1, 1):                                     # the core: 2 zeta
        xa_, ya_ = P(sgn * ZETA, math.atan2(ZETA, sgn * ZETA) / math.pi)
        g += line(xa_, ya_, xa_, yb0 + 2.0, color="#a0a0a0", sw=0.15, dash="0.5,0.4")
    ya2 = yb0 + 1.6
    g += arrow(P(-ZETA, 0)[0], ya2, P(ZETA, 0)[0], ya2, sw=0.2, head=0.6, both=True)
    g += eq(r"2\zeta", P(ZETA, 0)[0] + 0.8, ya2, fl, "w")[0]
    g += text(xp + wp / 2, yb1 - 2.2, [("disregistry", "b")], fl, anchor="middle")
    g += mixed(xp + wp / 2, yb0 + 6.4, [("$", r"\phi(x)=\tfrac b2-\tfrac b\pi\arctan\tfrac x\zeta"), ",  ",
                                        ("$", r"\zeta=\tfrac{d}{2(1-\nu)}")], fl, "middle")[0]
    return g, xp + wp + 3.0


def main():
    fl = SZ["label"]
    xl = 3.0 + textwidth("elastic half-crystal", fl) + 2.0 + 2.5 * 0.5
    body, right = sketch(xl, 13.4)
    out = pathlib.Path(__file__).resolve().parent.parent / "figures" / "pn_dislocation.svg"
    out.write_text(document(body, round(right + 1.0, 1), 27.0, "pn_dislocation", 0.0))
    print(out, round(right + 1.0, 1))


if __name__ == "__main__":
    main()

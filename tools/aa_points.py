"""aa_points.py: the AA points of the relaxed free-standing states, for the dots of the maps (CDB, Dec 8, 23:10: "find
the new AA after relaxation from the stacking energy and put the dots there? or are they not uniquely defined?").

AA is where the local stacking phi(r) (tools/aa_registry.jl: phi0 + u + chi (d0 + h) grad hbar, units of a, the lab
frame) is a lattice vector of the monolayer. These are isolated points: zeros of phi modulo the lattice. Each moiré cell
holds one (the stacking winds once around the registry torus per cell, and a smooth relaxation keeps that count, as an
index). Relaxation can add pairs of opposite index only if it folds the stacking map, which is checked here. The stacking
energy is no good guide for G/hBN, whose largest stacking energy is not at AA (AA is 0.87 of the range) and whose
relaxed maps have further local maxima, so the registry itself is used.

Method: phi is wrapped to the nearest lattice vector (the 60-degree cell: one of its four corners), the points where the
remainder is smallest are refined by a linear fit of the 3 x 3 points around them, and only remainders below 0.02 a are
kept. Positions are in the frame of the fields (units of L); tools/suspended_maps.py turns them into each map's frame.
Usage: python3 tools/aa_points.py REGISTRY_FOLDER [OUT.json]; writes tools/data/suspended/aa_relaxed.json by default."""
import json
import pathlib
import sys

import numpy as np
from scipy.ndimage import minimum_filter

ROOT = pathlib.Path(__file__).resolve().parent.parent
A1, A2 = np.array([-0.5, np.sqrt(3) / 2]), np.array([-1.0, 0.0])      # MoireRelax's lattice (units of a), 60 degrees
B = np.column_stack([A1, A2])
BI = np.linalg.inv(B)


def load(path):
    raw = pathlib.Path(path).read_bytes()
    n = int(np.frombuffer(raw[:8], np.int64)[0])
    x0, x1 = np.frombuffer(raw[8:24], np.float64)
    arr = np.frombuffer(raw[24:], np.float32).astype(float)
    px, py = arr[:n * n].reshape(n, n), arr[n * n:].reshape(n, n)       # [j, i]: at (xs[i], xs[j]), i.e. [y, x]
    return np.linspace(x0, x1, n), px, py


def wrapped(px, py):
    """phi minus its nearest lattice vector, and the distance to it (units of a)"""
    s = np.stack([px, py], -1) @ BI.T
    s0 = s - np.floor(s)
    W = np.stack([(s0 - np.array([d1, d2])) @ B.T for d1 in (0, 1) for d2 in (0, 1)])
    d = np.linalg.norm(W, axis=-1)
    k = np.argmin(d, axis=0)
    return np.take_along_axis(W, k[None, ..., None].repeat(2, -1), 0)[0], d.min(axis=0)


def aa_points(xs, px, py, tol=0.02, rmax=2.4):
    """the zeros of phi modulo the lattice: [(x, y)] in units of L, within |x|, |y| <= rmax"""
    W, d = wrapped(px, py)
    h = xs[1] - xs[0]
    cand = np.argwhere((d == minimum_filter(d, size=5, mode="nearest")) & (d < 0.25))
    out = []
    for iy, ix in cand:
        if not (1 <= iy < len(xs) - 1 and 1 <= ix < len(xs) - 1):
            continue
        # linear fit W ~ W0 + J (r - r0) on the 3 x 3 points around the candidate
        dy, dx = np.mgrid[-1:2, -1:2]
        Rr = np.column_stack([np.ones(9), (dx * h).ravel(), (dy * h).ravel()])
        Wn = W[iy - 1:iy + 2, ix - 1:ix + 2].reshape(9, 2)
        c, *_ = np.linalg.lstsq(Rr, Wn, rcond=None)
        W0, J = c[0], c[1:].T                                         # J[:, 0] = dW/dx, J[:, 1] = dW/dy
        try:
            step = -np.linalg.solve(J, W0)
        except np.linalg.LinAlgError:
            continue
        if np.abs(step).max() > 1.5 * h:
            continue
        x, y = xs[ix] + step[0], xs[iy] + step[1]
        if max(abs(x), abs(y)) > rmax:
            continue
        # the remainder at the refined point, from the fit; and the sign of the Jacobian (the index of the zero)
        if np.linalg.norm(W0 + J @ step) < tol:
            out.append((float(x), float(y), int(np.sign(np.linalg.det(J)))))
    # merge duplicates (one zero seen from two neighboring grid points)
    merged = []
    for p in out:
        if all(np.hypot(p[0] - q[0], p[1] - q[1]) > 2 * h for q in merged):
            merged.append(p)
    return merged


def main(folder, out):
    res = {}
    for f in sorted(pathlib.Path(folder).glob("*.bin")):
        xs, px, py = load(f)
        pts = aa_points(xs, px, py)
        res[f.stem] = [[round(x, 5), round(y, 5), s] for x, y, s in pts]
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out).write_text(json.dumps(res, indent=0))
    return res


if __name__ == "__main__":
    folder = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else ROOT / "tools" / "data" / "suspended" / "aa_relaxed.json"
    r = main(folder, out)
    print(len(r), "states ->", out)

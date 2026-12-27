"""Radial multiplier bounds used for 3.03 <= n <= 3.22."""

import runpy
from pathlib import Path
import sys
from flint import arb, fmpq

here = Path(__file__).resolve().parent
root = here.parent / "minorant"
path = root / "verify_pair.py"
sys.argv = [str(path), str(root / "certificates/lennard_jones.json")]
ns = runpy.run_path(str(path))
if (ns["m_exp"], ns["n_exp"]) != (12, 6):
    raise ArithmeticError("minorant exponents")


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def r(a, b=1):
    return arb(fmpq(a, b))


pi = arb.pi()
omega = 4 * pi / arb(3).sqrt()
v = r(197, 200)
u = r(1, 2)
norm = 1 + u + u * u / 3
b = pi / 3 * v * v * (1 + u / 2) ** 2 / norm
require(b > r(10025, 10000), b)
print("b =", b.str(14))
L = v * omega
alpha = r(13, 4)
beta = r(4, 5)
area = arb(3).sqrt() / 2
rate = 2 * pi / 5

# Small y. Redo the origin derivative enclosure for the minorant on a smaller interval.
tiny = fmpq(1, 16384)
ns["F2p"] = ns["origin_bound"](tiny)
hmin = area * (-rate * tiny).exp() * ns["F2p"] / omega**2
# P>=1-6t^2. Q>=1-(4/pi*t + 16*u*t^2 + 2*u^2*t^2)/norm.
# Cross-term lost from the unit disk lies in the outer annulus of width 2t.
# R/k^2 = ((Q-P^2)^2+P^2(1-P^2))/(Q*k^2).
t0 = arb(tiny).sqrt() / v
slope = (4 / pi + (16 * u + 2 * u**2) * t0) / norm
require(slope > 12 * t0, "small t")
rmax = (slope**2 + 12) / (1 - slope * t0) / L**2
print("origin H/k^2 >", hmin.lower().str(9), " R/k^2 <", rmax.upper().str(9))
require(rmax < r(26, 100) and hmin > alpha * rmax + beta, "origin")


def disks(t):
    # normalized overlaps of two unit disks with centers +/- t, 0<=t<1
    z = (1 - t * t).sqrt()
    A = (t.acos() - t * z) / 2
    B = (3 * A - t * z**3) / 4
    C = (5 * B - t * z**5) / 6
    E = z**3 / 3 - t * A
    F = z**5 / 5 - t * B
    p = 12 / pi * (8 * C / 15 + 8 * t * F / 3)
    q = (4 / pi * (A + u * (4 * B / 3 + 4 * t * E)) + u * u * p / 3) / norm
    return p, q


cells = 0
models = 0


def check(lo, hi, c, coeff, rem):
    global cells
    y = arb(lo).union(arb(hi))
    d = y - c
    p = coeff[-1]
    for a in coeff[-2::-1]:
        p = a + p * d
    H = area * (-rate * y).exp() * (p - rem)
    k2 = omega**2 * y
    tl = arb(lo).sqrt() / v
    pl, ql = disks(tl)
    if hi >= fmpq(197, 200) ** 2:
        P = pl
        R = ql * (1 + (3 * norm) ** 2)
    else:
        ph, qh = disks(arb(hi).sqrt() / v)
        P = pl.union(ph)
        Q = ql.union(qh)
        R = ((Q - P**2) ** 2 + P**2 * (1 - P**2)) / Q if Q > 0 else arb("nan")
    ok = H > alpha * R + beta * k2 * P**2 and R < r(26, 100) * k2
    if not k2 < r(49, 25):
        ok = ok and H > alpha * R + r(9, 5) * P**2
    if ok:
        cells += 1
        return
    if hi - lo < fmpq(1, 10**12):
        raise ArithmeticError(
            (lo, hi, H, k2, P, R, alpha * R + beta * k2 * P**2, R / k2)
        )
    m = (lo + hi) / 2
    check(lo, m, c, coeff, rem)
    check(m, hi, c, coeff, rem)


lo = tiny
end = fmpq(197, 200) ** 2
while lo < end:
    hi = min(lo + min(lo / 2, fmpq(1, 32)), end)
    c = (lo + hi) / 2
    rad = (hi - lo) / 2
    coeff, rt = ns["F_taylor"](1, c, rad)
    rem = rt + ns["rem_H"](1, rad, 0)
    models += 1
    check(lo, hi, c, coeff, rem)
    lo = hi
print("models", models, "cells", cells)
print("RADIAL SPECTRUM VERIFIED")

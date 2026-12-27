"""Shared exact definitions for the two checks."""

import json, sys, runpy
from pathlib import Path
from flint import arb_series
from verify_weights import *

here = Path(__file__).resolve().parent


def load_minorant():
    root = here.parent / "minorant"
    path = root / "verify_pair.py"
    sys.argv = [str(path), str(root / "certificates/lennard_jones.json")]
    ns = runpy.run_path(str(path))
    need((ns["m_exp"], ns["n_exp"]) == (12, 6), "minorant exponents")
    ns["F2p"] = ns["origin_bound"](fmpq(9, 65536))
    need(ns["F2p"] > 0 and C * d**2 / (6 * ns["a_lat"]) > r(111243, 100000), "gain")
    primitive = (C / (2 * d)) * (d**3 / 3)
    gain = primitive / ns["a_lat"]
    need(d < 2 / r(3).sqrt() and gain > r(111243, 100000), "limiting flux")
    print(
        "integral",
        primitive.str(15),
        "gain",
        gain.str(18),
        "certified margin",
        (gain - r(111215, 100000)).str(15),
        flush=True,
    )
    ctx.prec = 288
    return ns


d = r(1065, 1000)
C = r(5827, 1000)
L = K * 8 / 5
caps = [1 - r(i, 1000) / d for i in [458, 181, 0]]
tailmass = r(345, 1000000)


def jac(l, j):
    x = (T * r(5, 8)) ** 2
    return (
        sum(
            comb(j + 5, h) * comb(j + l, j - h) * x**h * (x - 1) ** (j - h)
            for h in range(j + 1)
        )
        * (T * r(5, 8)) ** l
    )


J = [[jac(l, j) for j in range(16)] for l in range(4)]


def transform(c, l):
    return sum(x * y for x, y in zip(J[l], c))


W = (1 - (T * r(5, 8)) ** 2) ** 5
f0 = L**2 / (24 * pi)


def witness():
    data = json.loads((here / "witness.json").read_text(), parse_float=arb)
    need(len(data) == 17, "witness length")
    b, g = data[:2]
    need(len(b) == len(g) == 16 and 0 < f0 * b[0] and f0 * b[0] < d / C, "diagonal")
    print("capped diagonal", (C * f0 * b[0]).str(12), " < ", d.str(5))
    result = []
    for i in range(3):
        u, z, f, e, h = data[2 + 5 * i : 7 + 5 * i]
        need(
            len(u) == len(z) == len(e) == len(h) == 16 and f > 0 and f < 1,
            "sampling data",
        )
        # Reconstruct pivot coefficients, so all cancellations are identities.
        u[0] = (d - pi * f / 6) / f0
        u[1] = u[2] = arb(0)
        z[0] = arb(0)
        p = transform(u, 0)
        t = transform(z, 1)
        a1, b1 = J[0][1], J[0][2]
        det = a1(0) * b1(1) - a1(1) * b1(0)
        need(not det.contains(0) and J[1][0](1) > 0, "elimination")
        u[1] = ((1 - f - p(0)) * b1(1) + p(1) * b1(0)) / det
        u[2] = (-a1(0) * p(1) - (1 - f - p(0)) * a1(1)) / det
        z[0] = -t(1) / J[1][0](1)
        for l, v in ((2, e), (3, h)):
            v[0] = arb(0)
            need(J[l][0](1) > 0, "angular pivot")
            v[0] = -transform(v, l)(1) / J[l][0](1)
        result.append((u, z, f, e, h))
    return b, g, result


def taylor_model(ns, side, lo, hi, node=False):
    c = (lo + hi) / 2
    rad = (hi - lo) / 2
    co, rt = ns["F_taylor"](side, c, rad)
    if node:
        need(c == 1 and side == 1, "node position")
        # Bound F(y)/(y-1)^2. Remainders for second derivatives suffice.
        rem = (
            rt * ns["K"] * (ns["K"] + 1) / arb(rad) ** 2 + ns["rem_H"](side, rad, 2)
        ) / 2
        co = co[2:]
    else:
        rem = rt + ns["rem_H"](side, rad, 0)
    return c, arb_poly(co), rem

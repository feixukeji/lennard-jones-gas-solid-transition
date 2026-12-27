"""Recheck the integer strip certificate, analytic bridge and angular integral.
No search code or output other than the integer coordinates is trusted.
Run from any directory. Requires python-flint and g++.
"""

import gzip, subprocess, sys, tempfile
from pathlib import Path
from math import gcd
from flint import arb, ctx, fmpq

ctx.prec = 120
here = Path(__file__).resolve().parent


def Q(n, d=1):
    return arb(fmpq(n, d))


def need(b, *why):
    if not b:
        raise ArithmeticError(why)


def Z(j):
    u = Q(j, 2)
    return 6 * u.zeta() * (u.zeta(Q(1, 3)) - u.zeta(Q(2, 3))) / Q(3) ** u


pi = arb.pi()
arc = pi / 6
h = arb(3).sqrt() / 2
rho = 1 / h
a = (Z(12) / Z(6)) ** Q(1, 6)
P = a**-12
A = 2 * a**-6
E = Z(6) ** 2 / (2 * Z(12))
need(a**-2 > Q(1019905040, 10**9), a)
need(a**-2 < Q(1019905041, 10**9), a)
need(E < Q(3382123479, 10**9), E)


def f(t):
    return P / t**6 - A / t**3


def upper(x):
    return x.upper().str(11)


def checker(path):
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        exe = Path(tmp) / "verify_strip"
        subprocess.run(
            ["g++", "-std=c++17", "-O3", here / "verify_strip.cpp", "-o", exe],
            check=True,
        )
        with gzip.open(path, "rb") as stream:
            out = subprocess.run(
                [exe], input=stream.read(), stdout=subprocess.PIPE, check=True
            )
        lines = out.stdout.decode().splitlines()
        need(lines.pop() == "STRIPS VERIFIED")
        print("STRIPS VERIFIED", len(lines), flush=True)
        return [tuple(map(int, t.split())) for t in lines]


def bridge():
    # t is squared distance. Symmetric second difference bound at r=1.
    v = Q(999999, 10**6)
    l = Q(12, 100)
    need(f(v) < 0, "negative energy")
    need(f(Q(1014, 1000)) < f(1), "right endpoint")
    need((6 * P / v**7 - 3 * A / v**4) < Q(41, 100), "slope")
    need(a > Q(99, 100), "spacing")
    need((f(v - l) + f(v + l)) / 2 - f(v) < Q(127, 10) * l * l)
    need(Q(42) * P > 12 * A * Q(114, 100) ** 3)
    need(Q(42) * P < 12 * A * Q(2) ** 3)
    # bound all four nearest-neighbour jump integrals t>=0.
    c0 = Q(999999, 10**6)
    L0 = (c0 * h - Q(1, 2000)) ** 2
    u = c0 / 2 - Q(1, 1000) * h
    need(L0 + (c0 / 2) ** 2 > Q(99, 100))

    def F(z):
        return max(Q(0), (f(z) - f(1)).upper())

    J = Q(0)
    for i in range(800):
        t = Q(i, 100)
        # b + J/2 == 0: squared length in [L0+...,1.01].
        z = L0 + (u * min(t / 7, Q(1))) ** 2
        # |b + J/2| == 1: [0.99, ...].
        y = Q(105, 100) if i < 100 else 1 - u * (t - 1) / 7
        top = (h + Q(3, 2000)) ** 2 + y * y
        J += (F(z) + max(F(Q(99, 100)), F(top))) / 100
    need((h + Q(1, 2000)) ** 2 + Q(1, 4) < Q(101, 100))
    # For eta=0 use the exact X=c*h+s/2. It can give z>1 but z<=1.01.
    need(f(Q(101, 100)) < f(1))
    # Each tuple gives constant and coefficient of p=2*tan(beta), p<=.002
    H = 400
    g = Q(2)
    d = Q(5)
    log = (H / d).log()
    s2 = Q(1, 2000)  # s^2 <= s2*p
    T = (Q(1, 24 * H), log / (4 * g))
    B = g * log / 12 + 2 * H * s2 / 3
    D = g * log / 6 + 2 * H * s2
    # per physical length, including 60 degree sawtooth.
    m4, m5, m6 = [Z(k) - 6 for k in (4, 5, 6)]
    j1 = 2 * h * J
    # Project the first shells before estimating the remainder by r.
    full5 = m5
    j2 = Q(0)
    for d in range(-24, 25):
        for k in range(-24, 25):
            r = d * d + d * k + k * k
            if 1 < r <= 12**2:
                z = h * abs(d)
                j2 += z * (6 + Q(2001, 1000) * z + abs(Q(2 * k + d, 2))) * (-f(Q(r)))
                m4 -= Q(1, r * r)
                m5 -= Q(r) ** Q(-5, 2)
    j2 += A * (6 * m5 + Q(301, 100) * m4)
    print("jump sums", upper(j1), upper(j2))
    vals = []
    for i, t in enumerate(T):
        nn = (
            Q(508, 10) * (Q(9, 8) * t + Q(3, 8) * B * i)
            + 3 * Q(41, 100) * (2 * H + 2) * s2 * i
        )
        far = 3 * A / 2 * ((D * i + t + 2 * H * s2 * i) * m6 + 6 * full5 * s2 * i)
        vals.append((nn + far + (j1 + j2) * i) * rho / a * 2 / arb(3).sqrt())
    print("BRIDGE affine coefficients", *(upper(x) for x in vals), "J=", upper(J))
    return vals


# 2 surface energies from the two frozen half planes.
R = 40
half = [
    (i, j, i * i + i * j + j * j)
    for j in range(2 * R + 1)
    for i in range(-2 * R, 2 * R + 1)
    if (j or i > 0) and i * i + i * j + j * j <= R * R
]
w = {r: -f(arb(r)) for i, j, r in half}
rad = 1 / arb(3).sqrt()
tail = A * rho**2 * pi * (1 + rad / R) ** 5 / (3 * (R - rad) ** 3)


def cost(m, n, z):
    length = arb(m * m + m * n + n * n).sqrt()
    shells = {}
    for i, j, r in half:
        shells[r] = shells.get(r, 0) + abs(m * j - n * i)
    tot = sum(w[r] * k for r, k in shells.items())
    y = ((tot + Q(z, 2 * 10**9)) / length + tail) / a
    need(y > 0 and y < 3, m, n, y)
    return y


def calc(raw, div):
    poly = bridge()
    print("surface tail <=", upper(tail / a))
    table = {}
    for m, n, z in raw:
        need((m, n) not in table)
        table[m, n] = cost(m, n, z)
    nodes = [(Q(0), Q(0), Q(0))]
    for (m, n), v in table.items():
        if m * m > 2 * m * n + 2 * n * n:  # n/m < (sqrt(3)-1)/2
            g = gcd(m + 2 * n, m - n)
            other = table[(m + 2 * n) // g, (m - n) // g]
            b = (h * n / (m + Q(n, 2))).atan()
            need(2 * b < arc)
            nodes.append((2 * b, v, other))
    nodes.sort(key=lambda z: z[0])
    need(2 * len(nodes) == len(raw) + 2)
    edges = [Q(0)] + [(x[0] + y[0]) / 2 for x, y in zip(nodes, nodes[1:])] + [arc]
    err = Q(0)
    data = []
    quad = Q(0)
    mx = Q(0)
    for (alpha, x, y), lo, hi in zip(nodes, edges, edges[1:]):
        need(lo < hi and (lo < alpha or alpha == 0) and alpha < hi)
        mx = max(mx, (hi - alpha).upper(), (alpha - lo).upper())
        quad += ((alpha - lo) ** 2 + (hi - alpha) ** 2) / (2 * arc)
        b = alpha / 2
        data.append((b.sin(), b.cos(), (hi - lo) * x / arc, (hi - lo) * y / arc))
    need(mx < Q(19, 10000), mx)
    need(1 / (Q(19, 20000).cos() ** 2) < Q(1000002, 1000000))
    err = poly[0] + Q(1000002, 1000000) * quad * poly[1]
    print(
        "positive nodes",
        len(nodes) - 1,
        "max residual",
        upper(mx),
        "mean abs residual",
        upper(quad),
        "bridge mean <=",
        upper(err),
    )
    # W_A=2|sin(arc-|x|)|, W_B=2 sin(min(|x|,2arc-|x|)).
    lip = 2 * sum(max(x.upper(), y.upper()) for sb, cb, x, y in data)
    gap = arc / (2 * div)

    def at(t):
        st, ct = t.sin(), t.cos()
        val = Q(0)
        for sb, cb, x, y in data:
            for si, co in (
                (st * cb + ct * sb, ct * cb - st * sb),
                (st * cb - ct * sb, ct * cb + st * sb),
            ):
                u = abs(si)
                wa = abs(co / 2 - h * u)
                wb = u.min(h * co - u / 2)
                val += x * wa + y * wb
        return val + err

    print("Lipschitz <=", upper(lip), "grid loss <=", upper(gap * lip))
    values = [at(arc * k / div) for k in range(div + 1)]
    point = [111169, 110847, 109955, 108967, 108133, 107670, 107690]
    band = [111192, 110870, 109978, 108990, 108156, 107713]
    for j, k in enumerate(range(0, div + 1, div // 6)):
        print("angle", k * 30 // div, "upper", upper(values[k]))
        need(values[k] < Q(point[j], 100000), "angle", j)
    for k in range(6):
        sub = values[div * k // 6 : div * (k + 1) // 6 + 1]
        bound = max(y.upper() for y in sub) + gap * lip
        print("band", 5 * k, 5 * (k + 1), upper(bound))
        need(bound < Q(band[k], 100000), "band", k)
    cap = max(y.upper() for y in values) + gap * lip
    print("C(theta) <=", upper(cap), flush=True)
    need(len(raw) == 832 and cap < Q(111192, 100000))
    print("JOINING BOUND VERIFIED")
    return at


if __name__ == "__main__":
    calc(checker(here / "strip.gz"), 2400)

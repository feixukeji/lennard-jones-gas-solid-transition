"""Rigorous radial moments and angular interpolation. No search dependencies."""

from math import factorial as fac, comb
from flint import ctx, arb, arb_poly, arb_mat, fmpq

ctx.prec = 288


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def r(i, j=1):
    return arb(fmpq(i, j))


pi = arb.pi()
K = 4 * pi / r(3).sqrt()
D = K / 2
amp = 16 * pi / (3 * r(23, 15))
N = 60
T = arb_poly([0, 1])


def js(n, z):
    return z.bessel_j(n) / z**n


def root(n, i, mix=False):
    def value(x):
        return x * x.bessel_j(n) + 6 * x.bessel_j(n + 1) if mix else x.bessel_j(n)

    lo = r(i, 10)
    hi = lo + r(1, 10)
    s = 1 if value(lo) > 0 else -1
    need(s * value(lo) > 0 and s * value(hi) < 0, "zero bracket")
    for _ in range(200):
        x = (lo + hi) / 2
        z = s * value(x)
        if z > 0:
            lo = x
        elif z < 0:
            hi = x
        else:
            raise ArithmeticError("zero sign")
    return lo.union(hi)


def moments():
    # j_n=J_n(z)/z^n, compact integration in z=D*r.
    z = [r(0), D * r(9, 20), D * r(4, 5)]
    for n, ix in ((3, [63, 97, 130]), (4, [75, 110, 143])):
        need(r(ix[0], 10).bessel_j(n) > 0, "sign before first root")
        u = [root(n, i) for i in ix]
        need(
            u[0] < 3 * pi
            and u[1] - u[0] < 2 * pi
            and u[2] - u[1] < 2 * pi
            and 4 * D - u[2] < pi,
            "spacing",
        )
        w = [
            root(n - 1, i, True) for i in ([57, 89, 120] if n == 3 else [69, 102, 133])
        ]
        need(0 < w[0] < u[0] < w[1] < u[1] < w[2] < u[2] < 4 * D, "interlacing")
        t = 4 * D
        need(
            (t * t.bessel_j(n - 1) + 6 * t.bessel_j(n)) * t.bessel_j(n) > 0,
            "last interval",
        )
        z += w
    z = [z[i] for i in [0, 1, 2, 3, 6, 4, 7, 5, 8]] + [4 * D]
    need(all(a < b for a, b in zip(z, z[1:])), "order")
    for j, q in enumerate((458, 181)):
        need(amp * (js(2, z[j + 1]) + 6 * js(3, z[j + 1])) ** 2 > r(q, 1000), "cap")

    def series(n):
        c = [r((-1) ** j, 2 ** (n + 2 * j) * fac(j) * fac(j + n)) for j in range(101)]
        need(abs(c[-1]) * (4 * D) ** 200 < r(1, 10**100), "Bessel truncation")
        return arb_poly(c)

    p = ((series(2) + 6 * series(3)) * (series(3) + 6 * series(4))).coeffs()
    out = [[], [], []]
    for j in range(2 * N + 2):
        a = arb_poly([v / (3 + j + 2 * i) for i, v in enumerate(p)])
        I = [4 * amp / D * 2**j * u ** (3 + j) * a(u * u) for u in z]
        # beyond degree 100 the uniform product error is < 1e-98
        err = 4 * amp / D * (4 * D) ** 3 * (8 * D) ** j * r(1, 10**98)
        for i in range(3):
            v = (
                I[i + 1] - I[i]
                if i < 2
                else sum((-1) ** (k - 2) * (I[k + 1] - I[k]) for k in range(2, 9))
            )
            out[i].append(v + arb(0, err.upper()))
    return out


def tail():
    for n in range(1, 6):
        z = 4 * D
        J = z.bessel_j(n)
        need(
            z * J**2
            + ((n + r(1, 2)) * J - z * z.bessel_j(n + 1)) ** 2
            / z
            / (1 - (n * n - r(1, 4)) / z**2)
            < r(81, 100),
            "tail energy",
        )
    m0 = arb(0)
    m2 = arb(0)
    end = 96
    step = r(1, 512)
    for i in range(2048, end * 512):
        z = D * (2 * i + 1) * step / 2
        R = D * step / 2
        low = z - R
        hi = z + R
        err = r(9, 10) * R / low.sqrt()
        x, y, w = [z.bessel_j(n) for n in (2, 3, 4)]
        v = (
            4
            * amp
            * step
            * (abs(x + 6 * y / z) + err * (1 + 6 / low + 6 / low**2))
            * (abs(y + 6 * w / z) + err * (1 + 6 / low + 6 / low**2))
            / low**3
        )
        m0 += v
        m2 += v * (hi / D) ** 2
    z = end * D
    J = z.bessel_j(2)
    U = z * J**2 + ((r(5, 2) * J - z * z.bessel_j(3)) ** 2 / z) / (1 - r(15, 4) / z**2)
    factor = U * (r(1, 2) + r(5, 2) / z) + 12 / z + 36 / z**2
    m0 += 4 * amp / D * factor / (3 * z**3)
    m2 += 4 * amp / D**3 * factor / z
    print("tail m0 m2", m0.str(10), m2.str(10))
    need(m0 < r(345, 10**6) and m2 < r(149, 10000), "tail moments")


def angle_polys():
    # x = squared vertical component. cos-average at order 2s, including factorial.
    result = []
    for s in range(N + 1):
        v = arb_poly()
        for i in range(s + 1):
            j = s - i
            I = fmpq(1, 2 * j + 1)
            for k in range(1, i + 1):
                I *= fmpq(2 * k, 2 * j + 2 * k + 1)
            v += T**i * (1 - T) ** j * arb(I / (fac(2 * i) * fac(2 * j)))
        result.append(v * (-1) ** s)
    return result


def bern(n, right):
    return arb_mat(
        [
            [
                r(comb(j, i), comb(n, i)) * right**i if j >= i else arb(0)
                for i in range(n + 1)
            ]
            for j in range(n + 1)
        ]
    )


def build():
    tail()
    mm = moments()
    pol = angle_polys()
    out = []
    U = bern(N, r(1))
    for i, M in enumerate(mm):
        need(M[0] > 0 and M[0] < 1, "mass")
        print("bin", i, "mass", M[0].str(12))
        W = arb_mat(N + 1, N + 1)
        for j in range(1, N + 1):
            for h in range(j + 1):
                W[j, h] = -M[2 * j] * pol[j][h]
        V = W * U.transpose()
        gap = [arb_poly([V[j, h] for j in range(1, N + 1)]) for h in range(N + 1)]
        s = (
            arb_poly(
                [
                    M[2 * j + 1]
                    * pi
                    * r((-1) ** j, 2 ** (2 * j + 2) * fac(j) * fac(j + 1))
                    for j in range(N + 1)
                ]
            )(T * T)
            * T
            if i < 2
            else None
        )
        need((8 * D) ** (2 * N + 2) / fac(2 * N + 2) < r(1, 10**20), "cos remainder")
        need((2 * D) ** (2 * N + 2) / fac(2 * N + 2) < r(1, 10**30), "sin remainder")
        out.append((M[0], gap, s))
    print("ANGULAR AND MASS BOUNDS VERIFIED", flush=True)
    return out


if __name__ == "__main__":
    build()

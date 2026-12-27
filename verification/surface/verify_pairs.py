"""Interval proof of the real-space inequalities for all distances."""

from verify_common import *
from verify_weights import build


def prove(ns):
    bins = build()
    masses = [v[0] for v in bins]
    masses[2] += tailmass
    b, g, params = witness()

    def coeff(c):
        return [
            t * r(16 * (-1) ** i * fac(i + 5), fac(i)) / (pi * L**4)
            for i, t in enumerate(c)
        ]

    b = coeff(b)
    g = coeff(g)
    params = [(coeff(u), coeff(z), f, coeff(e), coeff(h)) for u, z, f, e, h in params]

    def short(q, l):
        return sum(
            abs(t)
            * (L / 2) ** (6 + l + 2 * i)
            * r(1, fac(6 + l + 2 * i))
            * r(1, 2) ** (l + 2 * i)
            for i, t in enumerate(q)
        )

    def tail(q):
        return sum(abs(t) for t in q)

    en = r(1).bessel_j(0) ** 2 + (r(1).bessel_j(0) / 2 - r(1).bessel_j(1)) ** 2 / r(
        5, 4
    )
    R = r(84)
    alpha = (1 - 1 / (D * R)) * en / (1 + 1 / (2 * D * R)) ** 2 / (pi * D)
    need(alpha > r(4, 100), "pedestal tail")
    cost = arb(0)
    for i, (u, z, f, e, h3) in enumerate(params):
        need(tail(u) + tail(e) + tail(h3) + tail(z) < alpha * f * R**3, "tail single")
        need(
            2 * (tail(u) + tail(e)) + C * caps[i] * (tail(b) + tail(g))
            < 2 * alpha * f * R**3,
            "tail double",
        )
        cost += (
            masses[i]
            * C
            * caps[i]
            * (
                2 * (short(u, 0) + short(e, 2))
                + short(z, 1)
                + short(h3, 3)
                + C * caps[i] * (short(b, 0) + short(g, 2))
            )
        )
    dmin = ns["a_lat"] / 2
    need(cost < dmin**-12 - 2 * dmin**-6 + 2 * ns["e_tri"], "small radii")
    print("near cost", cost.str(9), "tail pedestal", alpha.str(9), flush=True)
    # Taylor polynomials for r^6 times the inverse transforms.
    kmax = 20
    count = [0, 0]

    def cell(lo, hi, paid):
        c = (lo + hi) / 2
        radius = (hi - lo) / 2
        need(arb(radius) * L < 1, "expansion radius")
        J = [(L * c).bessel_j(i) for i in range(40 + kmax)]

        def bj(j):
            return (-1 if j < 0 and j % 2 else 1) * J[abs(j)]

        def trans(x, l):
            coef = [
                sum(t * bj(6 + l + 2 * i + h) for i, t in enumerate(x))
                for h in range(-kmax, kmax + 1)
            ]
            pol = arb_poly(
                [
                    sum(
                        (-1) ** j * comb(k, j) * coef[kmax + 2 * j - k]
                        for j in range(k + 1)
                    )
                    * (L / 2) ** k
                    / fac(k)
                    for k in range(kmax + 1)
                ]
            )
            # d^n J_m = 2^-n sum (-1)^j C(n,j) J_(m-n+2j).
            return pol + arb(0, (tail(x) / fac(kmax + 1)).upper())

        def floorj(n):
            co = [(D * c).bessel_j(i) for i in range(n + kmax + 1)]

            def fj(j):
                return (-1 if j < 0 and j % 2 else 1) * co[abs(j)]

            return arb_poly(
                [
                    sum(
                        (-1) ** j * comb(k, j) * fj(n + 2 * j - k) for j in range(k + 1)
                    )
                    * (D / 2) ** k
                    / fac(k)
                    for k in range(kmax + 1)
                ]
            ) + arb(0, r(1, fac(kmax + 1)).upper())

        r6 = (T + arb(c)) ** 6
        floor = (T + arb(c)) ** 4 * (floorj(1) ** 2 - floorj(0) * floorj(2)) * (1 / pi)
        v = trans(b, 0)
        w = trans(g, 2)
        pieces = []
        for i, (u, z, f, e, h3) in enumerate(params):
            p = trans(u, 0) + f * floor
            q = trans(z, 1)
            E = trans(e, 2)
            H3 = trans(h3, 3)
            u0 = p - E + q - H3
            u3 = p - E - q + H3
            u1 = u0 + r(2, 3) * (4 * E - q + 9 * H3)
            u2 = u3 - r(2, 3) * (-4 * E - q + 9 * H3)
            pieces.append(
                (
                    2 * (p + E) - C * caps[i] * (v + w),
                    2 * (p - E) - C * caps[i] * (v - w),
                    u0,
                    u1,
                    u2,
                    u3,
                )
            )
        if paid:
            yc, cf, rem = taylor_model(ns, 0, lo**2, hi**2)

        def worst(bound, a, b, c, d, depth=0):
            bound = max(bound, a, d)
            if b <= bound and c <= bound:
                return bound
            if depth >= 12:
                return max(bound, b, c)
            p, q, r = (
                ((a + b) / 2).upper(),
                ((b + c) / 2).upper(),
                ((c + d) / 2).upper(),
            )
            s, t = ((p + q) / 2).upper(), ((q + r) / 2).upper()
            v = ((s + t) / 2).upper()
            return worst(worst(bound, a, p, s, v, depth + 1), v, t, r, d, depth + 1)

        def check(l, h):
            y = arb(l).union(arb(h))
            x = y - c
            loss = arb(0)
            for i, ps in enumerate(pieces):
                loss += (
                    masses[i]
                    * C
                    * caps[i]
                    * worst(
                        max([arb(0)] + [(-p(x)).upper() for p in ps[:2]]),
                        *[(-p(x)).upper() for p in ps[2:]],
                    )
                )
            if loss.is_zero():
                count[0] += 1
                return
            amount = arb(0)
            if paid:
                s = y * y
                amount = r6(x) * (-2 * pi * s / 5).exp() * (cf(s - yc) - rem)
                if amount > loss:
                    count[1] += 1
                    return
            need(h - l > fmpq(1, 10**10), ("pair", float(l), amount, loss))
            mid = (l + h) / 2
            check(l, mid)
            check(mid, h)

        check(lo, hi)

    l = fmpq(1, 2)
    while l < fmpq(9, 4):
        hi = min(fmpq(9, 4), l + min(l / 10, fmpq(1, 32)))
        cell(l, hi, True)
        l = hi
    while l < 84:
        hi = min(fmpq(84), l + fmpq(1, 6))
        cell(l, hi, False)
        l = hi
    print("PAIR INEQUALITY VERIFIED", count, flush=True)


if __name__ == "__main__":
    prove(load_minorant())

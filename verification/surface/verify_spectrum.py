"""Certified comparison of the two Fourier multipliers."""

from verify_common import *
from verify_weights import build

ctx.cap = 38
need(4000 * 128 * r(1, 8) ** 38 * 8 / 7 < r(1, 10**26), "Cauchy error")


def ptaylor(c, h):
    t = arb_series([c, h])
    z = (1 - t * t).sqrt()
    ac = t.acos()
    p = (
        (2 - r(270, 23) * t**2 + r(720, 23) * t**4) * ac
        + (
            2 * t
            - r(398, 69) * t**3
            - r(8108, 345) * t**5
            + r(752, 115) * t**7
            - r(96, 115) * t**9
        )
        * z
    ) / pi
    f = 2 / pi * ((1 + 2 * t**2) * ac - 3 * t * z)
    return arb_poly(p.coeffs()), arb_poly(f.coeffs())


def ball(v):
    return arb(0, arb(v).abs_upper())


def cut(v):
    if len(v) <= 24:
        return v
    return v.truncate(24) + ball(sum(abs(t) for t in v.coeffs()[24:]))


def div1(v):
    return v(T + 1).right_shift(1)(T - 1)


def shift0(p, k, h):
    return p.right_shift(k) * (1 / h**k)


def prove(ns):
    bins = build()
    b, g, params = witness()
    B = transform(b, 0)
    G = transform(g, 2)
    A = [transform(u, 0) for u, z, f, e, h in params]
    Z = [transform(z, 1) for u, z, f, e, h in params]
    E = [transform(e, 2) for u, z, f, e, h in params]
    J = [transform(h, 3) for u, z, f, e, h in params]
    F = [f for u, z, f, e, h in params]
    M = [v[0] for v in bins]
    M[2] += tailmass
    area = r(3).sqrt() / 2
    rate = 2 * pi / 5
    count = [0] * 3
    R = r(1)

    def verify_poly(p, label):
        def check(a, b):
            u = a.union(b)
            if p(u) > 0:
                return
            need(b - a > r(1, 10**8), (label, a, p(u)))
            mid = (a + b) / 2
            check(a, mid)
            check(mid, b)

        check(-R, R)

    def block(lo, hi, kind, model, tailquadratic):
        # Local polynomials in u, |u|<=1, t=cc+hh*u
        zero = lo == 0
        cc = arb((lo + hi) / 2 if not zero else 0)
        hh = arb(hi) - cc
        t = cc + T * hh
        y = t * t
        w = W(t)
        # H or H/t^2 (at zero), H/(t-1)^2 (kind 1 or 2)
        if model is None:
            H = arb_poly([area * (-rate * arb(hi) ** 2).exp() * ns["F2p"]])
        else:
            c, v, rem, node = model
            V = v(y - c) + ball(rem)
            if node and kind == 0:
                V *= (y - 1) ** 2
            elif node:
                V *= (t + 1) ** 2
            dt = -rate * (y - y[0])
            need(abs(dt(ball(1))) < 1, "exponential radius")
            exp = arb_poly([r(1, fac(j)) for j in range(25)])(dt) + ball(r(3, fac(25)))
            H = cut(area * (-rate * y[0]).exp() * exp * V)
        # Cubic in x = squared vertical component
        main = [arb_poly() for _ in range(4)]
        n = N + 1
        shift = [arb_poly() for _ in range(n + 1)]
        if kind == 0:
            need(hh * 16 < 1 - cc, "Taylor disk")
            pp, f = ptaylor(cc, hh)
            err = ball(r(1, 10**26))
            P = pp + err
            S = [u[2].right_shift(1)(t) for u in bins[:2]]
            S.append(pp * (K / 2) - S[0] - S[1])
            S = [cut(s) + err for s in S]  # integrals divided by t
            main[0] = cut(H * cut((B - G)(t) * w))
            main[1] = cut(H * cut(2 * G(t) * w))
            for i in range(3):
                a0 = (A[i] - E[i])(t) * w + f * F[i]
                a1 = 2 * E[i](t) * w
                z0 = (Z[i] - 3 * J[i])(t) * w
                z1 = 4 * J[i](t) * w
                if zero:
                    b0 = cut(shift0(a0 - pp, 1, hh)) + err
                    b1 = cut(shift0(a1, 1, hh))
                    z0 = cut(shift0(z0, 1, hh))
                    z1 = cut(shift0(z1, 1, hh))
                else:
                    b0 = cut(a0 - pp) + err
                    b1 = cut(a1)
                    z0 = cut(z0)
                    z1 = cut(z1)
                a0 = cut(a0) + err
                a1 = cut(a1)
                s0 = S[i] if zero else S[i] * t
                ps = cut(P * s0)
                main[0] -= M[i] * b0**2
                main[1] -= M[i] * (2 * b0 * b1 + z0**2) - 2 * ps * z0
                main[2] -= M[i] * (b1 * b1 + 2 * z0 * z1) - 2 * ps * z1
                main[3] -= M[i] * z1**2
                pre = cut(2 * P if zero else 2 * P * y)
                if i == 2:
                    verify_poly(a0, ("positive A", lo))
                    verify_poly(a0 + a1, ("positive A", lo))
                    if tailquadratic:
                        term = pre * (r(149, 10000) * K**2 / 6)
                        main[0] -= term * a0
                        main[1] -= term * (a0 + a1)
                        main[2] -= term * a1
                    else:
                        need(not zero, "tail branch")
                        term = 2 * P * (2 * tailmass)
                        main[0] -= term * a0
                        main[1] -= term * a1
                # exact Bernstein product of linear and degree 60 polynomials
                v0 = cut(pre * a0)
                v1 = cut(pre * (a0 + a1))
                for l, q in enumerate(bins[i][1]):
                    value = cut(q(y)) + ball(r(1, 10**20))
                    shift[l] -= r(n - l, n) * v0 * value
                    shift[l + 1] -= r(l + 1, n) * v1 * value
        else:
            multiplier = arb_poly([arb(1)]) if model[3] else (1 - t) ** 2
            main[0] = cut(H * (B - G)(t))
            main[1] = cut(2 * H * G(t))
            if kind == 1:
                delta = arb(1 - lo)
                ep = 6 * delta**2 * delta.sqrt()
                eq = r(105, 100) * delta * delta.sqrt()
            for i in range(3):
                a0 = cut(div1(A[i] - E[i])(t))
                a1 = cut(div1(2 * E[i])(t))
                z0 = cut(div1(Z[i] - 3 * J[i])(t))
                z1 = cut(div1(4 * J[i])(t))
                mw = cut(multiplier * w) * M[i]
                main[0] -= mw * a0**2
                main[1] -= mw * (2 * a0 * a1 + z0**2)
                main[2] -= mw * (a1**2 + 2 * z0 * z1)
                main[3] -= mw * z1**2
                if kind == 1:
                    amax = abs(a0(ball(1))) + abs(a1(ball(1)))
                    zmax = abs(z0(ball(1))) + abs(z1(ball(1)))
                    err = F[i] * eq + ep
                    wmin = (1 - (arb(hi) * 5 / 8) ** 2) ** 5
                    main[0] -= M[i] * (2 * amax * err + err**2 / wmin + 2 * zmax * ep)
        # B positive at the endpoints. Affinity gives all directions.
        for sign in (-1, 1):
            verify_poly((B + sign * G)(t), ("B", lo, sign))
        main = [cut(p) for p in main]
        for l in range(n + 1):
            p = shift[l] + sum(main[j] * r(comb(l, j), comb(n, j)) for j in range(4))
            verify_poly(
                cut(p), ("spectral", kind, float(lo), float(hi), l, tailquadratic)
            )
        count[kind] += 1

    need(16 * r(2).sqrt() * r(103, 100) ** 2 / (pi * r(23, 15)) < 6, "P endpoint")
    need(32 * r(2).sqrt() / (15 * pi * r(99, 100).sqrt()) < r(105, 100), "Q endpoint")
    tiny = fmpq(3, 256)
    block(fmpq(0), tiny, 0, None, True)
    lo = tiny
    for kind, stop in enumerate((fmpq(99, 100), fmpq(1), fmpq(8, 5))):
        while lo < stop:
            hi = min(stop, lo + min(fmpq(1, 64), lo / 6))
            if kind == 0:
                hi = min(hi, lo + (1 - lo) / 10)
            if lo < fmpq(514, 10000):
                hi = min(hi, fmpq(514, 10000))
            if lo >= fmpq(94, 100) and lo < fmpq(106, 100):
                hi = min(hi, fmpq(106, 100))
                model = taylor_model(ns, 1, fmpq(87, 100), fmpq(113, 100), True) + (
                    True,
                )
            else:
                if lo < fmpq(94, 100):
                    hi = min(hi, fmpq(94, 100))
                model = taylor_model(ns, 1, lo**2, hi**2) + (False,)
            block(lo, hi, kind, model, hi <= fmpq(514, 10000))
            lo = hi
        print("segment", kind, "verified", count[kind], flush=True)
    need(count == [90, 1, 39], "all frequency patches")
    print("SPECTRAL INEQUALITY VERIFIED", count, flush=True)


if __name__ == "__main__":
    prove(load_minorant())

"""Certified constants for 3.03 <= n <= 3.22.
Only exact integer/rational and Arb ball arithmetic. No search input.
"""

from flint import fmpq, arb, ctx

ctx.prec = 112


def q(i, j=1):
    return arb(fmpq(i, j))


pi = arb.pi()
root3 = arb(3).sqrt()
rho = 2 / root3
b = q(10025, 10000)


def check(test, *msg):
    if not test:
        raise ArithmeticError(msg)


def Z(s):
    u = s / 2
    return 6 * u.zeta() * (u.zeta(q(1, 3)) - u.zeta(q(2, 3))) / arb(3) ** u


def B(s):
    return pi.sqrt() * ((s - 1) / 2).gamma() / (s / 2).gamma()


Z12 = Z(q(12))
Z11 = Z(q(11))
p6 = (Z(q(6)) / Z12) ** 2

# Angle grid on one fundamental arc. Half of A2, grouped by squared length.
radius = 36
grid = 20
shells = {}
m = 2 * radius
for j in range(m + 1):
    for i in range(-m, m + 1):
        r2 = i * i + i * j + j * j
        if (j or i > 0) and r2 <= radius**2:
            shells.setdefault(r2, []).append((q(2 * i + j, 2), j * root3 / 2))
length = [arb(x).sqrt() for x in shells]
rows = []
for h in range(grid + 1):
    th = h * pi / (6 * grid)
    c, s = th.cos(), th.sin()
    rows.append(
        [sum((abs(x * c + y * s) for x, y in v), arb(0)) for v in shells.values()]
    )
fac = rho / (pi / (12 * grid)).cos()


def moment(z):
    # max of sum rho/2 r^-z |v.e| truncated at radius, without the coefficient
    w = [r ** (-z) for r in length]
    return [sum((x * y for x, y in zip(row, w)), arb(0)) for row in rows]


rep = moment(q(12))


def tail(n, al):
    r = q(radius)
    rp = r - 1 / root3
    main = 2 * rho**2 * al * rp ** (3 - n) / (n - 3)
    err = (
        rho**2
        / 2
        * al
        * n
        * q(5, 36)
        * (1 + 1 / (2 * root3 * r))
        * (1 + 1 / (root3 * r)) ** (n + 1)
        * 2
        * pi
        * rp ** (1 - n)
        / (n - 1)
    )
    return main + err


def pair(n):
    zn = Z(n)
    a = (Z12 / zn) ** (1 / (12 - n))
    p = n / (12 - n) * a ** (-12)
    al = 12 / (12 - n) * a ** (-n)
    return a, p, al, a ** (-n) * zn / 2


def bounds(n, fine, upper_band=False):
    a, p, al, e = pair(n)
    s = n - 2
    gap = q(645, 1000)
    check(p < al and a < 1 and a > q(9, 10), "attractive lattice bonds")
    mean = rho / pi * (al * Z(n - 1) - p * Z11)
    contact = rho**2 * (
        al * B(n) * gap ** (3 - n) / (s * (n - 3)) - p * B(q(12)) * gap ** (-9) / 90
    )
    # finite attraction bounded from the left endpoint of the outer n interval
    cut = fac * max((al * x - p * y).upper() for x, y in zip(fine, rep)) + tail(n, al)
    cost = ((mean + cut) / 2 - contact) / a
    C = al * 2 * pi * arb(2) ** (1 - n) * (-(1 - n / 2).gamma()) / (n / 2).gamma()
    z = q(78, 100)
    d = pi / 2 * (e * z**4 / 2 + al * z ** (4 - n) / (4 - n) + p * z ** (-8) / 8) / C
    eta = d + q(52, 100) / C
    D = q(9, 10)
    W = q(15, 2) if upper_band else q(8)
    check(p / p6 > q(63, 100), n, "p/p6")
    check(eta < q(67, 100), n, "eta", eta)
    for lo, hi in [(q(0), q(15, 100)), (q(15, 100), q(1)), (q(1), q(14, 10))]:
        y = 0 if lo == 0 else lo ** (2 * s - 2)
        check((1 - eta * hi ** (2 - s)) * (D + W * y) > eta, n, "low", eta)
    # 1.4..1.7 then 1.7..infinity
    check(
        q(63, 100) * q(9, 5) * (W + D * q(17, 10) ** (2 - 2 * s) + q(17, 10) ** (-s))
        > C,
        n,
        "mid",
        C,
    )
    check(q(63, 100) * q(4, 5) * q(17, 10) ** 2 * W > C, n, "high")
    J = W + C
    lead = pi / (s * (pi / s).sin()) * J ** ((1 - s) / s)
    loss = D / s * J ** (-1 / s) * (1 / s).gamma() * (2 - 1 / s).gamma()
    lower = b**2 * C / (2 * pi * a) * (lead - loss)
    margin = lower - cost
    check(margin > q(646, 10000), n, "margin", margin, "lower", lower, "cost", cost)
    return (lower.lower(), cost.upper(), margin.lower())


print("radius", radius, "shells", len(shells), "angles", len(rows))

ans = []
for i in range(3030, 3220):
    fine = moment(q(i, 1000))
    for j in range(10):
        n = q(10 * i + j, 10000).union(q(10 * i + j + 1, 10000))
        ans.append(bounds(n, fine, upper_band=(i >= 3140)))
    if (i + 1) % 10 == 0:
        z = ans[-100:]
        print(
            "through",
            (i + 1),
            "last .01 min lower, max cost, min paired margin",
            *(
                x.str(8)
                for x in (
                    min(t[0] for t in z),
                    max(t[1] for t in z),
                    min(t[2] for t in z),
                )
            ),
            flush=True
        )
print("min margin", min(t[2] for t in ans).str(12))
print("RANGE VERIFIED")

#!/usr/bin/env python
"""Adapted from Sun and Hu, Crystallization for two-dimensional Lennard-Jones type
potentials, version 3. The derivative bound at zero is exposed as origin_bound.

Rigorous (ball arithmetic) verification of the sharp auxiliary function for a Mie (m,n)
potential with even m > n >= 4 on the triangular lattice; Lennard-Jones is (12,6).

Usage: python verify_pair.py certificates/lennard_jones.json

Input: certificate JSON (exponents, extra coordinates as exact rationals, reference coefficient lists as
exact hex doubles).  Nothing numerical in the certificate is trusted: residuals are recomputed here.

Normalised variables: s = r^2/a^2, y = |k|^2/k1^2.
  h(x) = V_L(r) + e^{-pi theta s} H1(s),   h^ corresponds to  V^_L(y) + e^{-pi theta y} H2(y),
  H1 = p1 + K p2,  H2 = p2 + K p1,  p(s) = P(s)[C + sum c_n/(s-n)^2 + d_n/(s-n)].
(theta = 2/5 is called h in the code.)  Proved by this program together with the lemmas of the paper:
  F1(s) = e^{pi theta s} V_S(s) - H1(s) > 0  off the node set N,     (i.e. h <= V)
  F2(y) = H2(y) + e^{pi theta y} V^_L(y) > 0  off N and {0},          (i.e. h^ >= 0)
for the EXACT solution (H1, H2) of the infinite interpolation system.
"""
import json, sys, time, argparse
from fractions import Fraction
from flint import arb, acb, arb_mat, acb_mat, fmpq, ctx

ctx.prec = 200

ap = argparse.ArgumentParser()
ap.add_argument("cert")
ap.add_argument("--K", type=int, default=24, help="Taylor order in cells")
ap.add_argument("--keep-going", action="store_true")
args = ap.parse_args()

T0 = time.time()
FAILS = []


def log(*a):
    print(f"[{time.time()-T0:7.1f}s]", *a, flush=True)


def require(cond, msg):
    if not cond:
        FAILS.append(msg)
        log("FAIL:", msg)
        if not args.keep_going:
            print("VERIFICATION FAILED")
            sys.exit(1)


def Q_(x):
    f = Fraction(x)
    return fmpq(f.numerator, f.denominator)


PI = arb.pi()
I = acb(0, 1)

# ---------------------------------------------------------------- certificate
cert = json.load(open(args.cert))
m_exp, n_exp = int(cert["m"]), int(cert["n"])
require(m_exp % 2 == 0 and n_exp % 2 == 0 and m_exp > n_exp >= 4, "exponents must be even with m > n >= 4")
P_, Qx = m_exp // 2, n_exp // 2
h = Q_(cert["h"])
require(h == fmpq(2, 5), "the analytic kernel bounds used here are proved for h = 2/5 only")
M = int(cert["M"])
Nq = int(cert["Nq"])
require(M >= 100 and Nq >= 100, "M and Nq must be at least 100")
extras = [Q_(x) for x in cert["extras"]]

b = arb(3).sqrt() / 2
BB = fmpq(4, 3)
kappa = 2 * PI / arb(3).sqrt()
tau0 = kappa if cert["split"] == "selfdual" else arb(Q_(cert["split"]))
hh = arb(h)
rate1 = tau0 - PI * hh                    # decay rate of the direct target
rate2 = kappa ** 2 / tau0 - PI * hh       # decay rate of the dual target
require(rate1 > 1 and rate2 > 1, "split parameter outside admissible window")

LSET = [0, 1, 3, 4, 7, 9]
nodes = [n for n in range(1, M + 1) if n % 12 in LSET]
N0 = [0] + nodes
NN = len(nodes)
require(cert["nodes"] == nodes, "node list mismatch")


def read_list(name, i):
    c = [arb(extras[3 * i])] + [arb(float.fromhex(x)) for x in cert[name]["c"]]
    d = [arb(extras[3 * i + 1])] + [arb(float.fromhex(x)) for x in cert[name]["d"]]
    require(len(c) == len(N0) and len(d) == len(N0), "coefficient list length")
    return c, d, arb(extras[3 * i + 2])


lists = [read_list("list1", 0), read_list("list2", 1)]


# ---------------------------------------------------------------- lattice constants
def L_chi(s):
    return (arb(s).zeta(arb(1) / 3) - arb(s).zeta(arb(2) / 3)) / arb(3) ** s


def Zlat(s):
    w = arb(fmpq(s, 2))
    return 6 * w.zeta() * L_chi(w)


Zm, Zn = Zlat(m_exp), Zlat(n_exp)
Acoef = arb(fmpq(n_exp, m_exp - n_exp))
Bcoef = arb(fmpq(m_exp, m_exp - n_exp))
a_lat = (Zm / Zn) ** (arb(1) / (m_exp - n_exp))
e_tri = (Acoef * Zm * a_lat ** (-m_exp) - Bcoef * Zn * a_lat ** (-n_exp)) / 2
Aa = Acoef * a_lat ** (-m_exp)
Ba = Bcoef * a_lat ** (-n_exp)
log(f"Mie ({m_exp},{n_exp})  a = {a_lat.str(20)}  e_tri = {e_tri.str(20)}  h(0) target = {(-2*e_tri).str(20)}")

# ---------------------------------------------------------------- sine product P(s) = sum_l P_l e^{i pi l s/6}
poly = [acb(1)]
for a in LSET:
    r = (I * PI * a / 6).exp()
    fac = [r * r, -2 * r, acb(1)]
    new = [acb(0)] * (len(poly) + 2)
    for i1, x in enumerate(poly):
        for i2, y in enumerate(fac):
            new[i1 + i2] += x * y
    poly = new
ph = acb(1)
for a in LSET:
    ph *= (-1 / (I * (I * PI * a / 12).exp())) ** 2
Pl = {l: poly[l + 6] * ph for l in range(-6, 7)}


def Pprod(s):
    out = arb(1)
    for a in LSET:
        out *= (2 * (PI * (s - a) / 12).sin()) ** 2
    return out


for s_ in (arb("0.37"), arb("5.9")):
    v = sum((Pl[l] * (I * PI * l * s_ / 6).exp() for l in range(-6, 7)), acb(0))
    require((v.real - Pprod(s_)).abs_upper() < arb("1e-40") and v.imag.abs_upper() < arb("1e-40"), "sine product coefficients")

# node constants Q_a, D_a and quadratic barrier P(s) >= .68 (s-m)^2 (endpoint values)
QD = {}
for a in LSET:
    Qa = (PI / 6) ** 2
    Da = arb(0)
    for d in LSET:
        if d != a:
            x = PI * (a - d) / 12
            Qa *= (2 * x.sin()) ** 2
            Da += x.cos() / x.sin()
    QD[a] = (Qa, Da * PI / 6)
    require(Qa > arb("1.75") and QD[a][1].abs_upper() < arb(fmpq(53, 25)), "Q_a, D_a bounds")
    require(Qa > arb("0.68"), "barrier at node")
for lo, hi in ((0, 1), (1, 3), (3, 4), (4, 7), (7, 9), (9, 12)):
    mid = fmpq(lo + hi, 2)
    half = fmpq(hi - lo, 2)
    require(Pprod(arb(mid)) / arb(half) ** 2 > arb("0.68"), f"barrier at midpoint of [{lo},{hi}]")


# ---------------------------------------------------------------- kernel and its bounds (h = 2/5)
def lam_of(t):
    return I / (b * (t + I * hh))


def z_of(t):
    return -arb(BB) / (t + I * hh) - I * hh


def qfun(t):
    return PI * z_of(t).imag


require(abs(lam_of(arb(0))) < 3 and abs(z_of(arb(0))) < 3, "lambda,z at 0")
require(qfun(arb(1)) > arb("0.187") and qfun(arb(fmpq(5, 6))) > arb("0.70"), "damping exponents")
require(abs(lam_of(arb(fmpq(5, 6)))) < arb("1.25") and abs(z_of(arb(fmpq(5, 6)))) < arb("1.32"), "last interval bounds")
require(2 * PI * hh * arb(BB) / (1 + hh ** 2) ** 2 > arb("2.48"), "slope of damping at t=1")
Qmin = arb("1.75")
Dmax = arb("2.12")
require(3 * (1 + Dmax + 3 * PI) / Qmin < 22, "prefactor 22")
require(arb("1.25") * (1 + Dmax + arb("1.32") * PI) / Qmin < arb("5.3"), "prefactor 5.3")
require(22 * 36 / (arb("0.187").exp() - 1) < 4000, "norm of S < 4000")
require(PI ** 2 * arb(fmpq(65, 18)) < 36 and 2 * PI * arb(fmpq(16, 3)) < 36, "variation constant 36")
absPl = [abs(Pl[l]) for l in range(0, 7)]
require((sum((absPl[l] * arb(fmpq(l, 6)) ** 2 for l in range(1, 7)), arb(0)) - arb(fmpq(65, 18))).abs_upper() < arb("1e-40"), "moment 65/18")
require((sum((absPl[l] * arb(fmpq(l, 6)) for l in range(1, 7)), arb(0)) - arb(fmpq(16, 3))).abs_upper() < arb("1e-40"), "moment 16/3")
require((absPl[0] + 2 * sum(absPl[1:], arb(0)) - 25).abs_upper() < arb("1e-40"), "atom variation 25")
# disk |t-u| <= 1/6 used for the quadrature error
require(1 / (b * (hh - arb(1) / 6)) < 5 and arb(BB) / (hh - arb(1) / 6) + hh < arb("6.2"), "disk bounds lambda,z")
for j in range(1, 7):
    u = arb(fmpq(2 * j - 1, 12))
    require(arb(BB) * (hh - arb(1) / 6) / (u * u + hh * hh - arb(1) / 36) - hh > arb("-0.081"), "disk bound Im z")

# ---------------------------------------------------------------- quadrature
gl = [arb.legendre_p_root(Nq, k, weight=True) for k in range(Nq)]
TQ, WQ, JQ = [], [], []
for j in range(1, 7):
    u = arb(fmpq(2 * j - 1, 12))
    for x, w in gl:
        TQ.append(u + x / 12)
        WQ.append(w / 12)
        JQ.append(j)
NQ = len(TQ)
TP = TQ + [arb(fmpq(j, 6)) for j in range(7)]       # all spectral points (quadrature + atoms)
NT = len(TP)
DQ = 2 * Nq - 1                                     # degree of exactness
quad_base = arb(1) / 3 / arb(2) ** DQ               # error <= (1/3) 2^-DQ * sup over the six disks (summed)
log(f"Gauss-Legendre nodes done; {NQ} points + 7 atoms")

# alpha_{j,n} = sum_{l>=j} P_l e^{i pi t_l n},  beta = same with t_l
alpha, beta = {}, {}
for j in range(1, 7):
    for n in N0:
        sa, sb = acb(0), acb(0)
        for l in range(j, 7):
            v = Pl[l] * (I * PI * fmpq(l * n, 6)).exp()
            sa += v
            sb += v * fmpq(l, 6)
        alpha[j, n], beta[j, n] = sa, sb
phase = []                                           # e^{-i pi t_q n}
for q in range(NQ):
    phase.append([(-I * PI * TQ[q] * n).exp() for n in N0])
log("phases done")


def masses(cl, dl, C):
    out = [None] * NT
    for j in range(1, 7):
        qs = range((j - 1) * Nq, j * Nq)
        X = [[-PI * cl[i] * beta[j, n] + I * dl[i] * alpha[j, n], PI * cl[i] * alpha[j, n]] for i, n in enumerate(N0)]
        Ph = acb_mat([phase[q] for q in qs])
        R = Ph * acb_mat(X)
        for r_, q in enumerate(qs):
            out[q] = 2 * PI * WQ[q] * (R[r_, 0] + TQ[q] * R[r_, 1])
    for j in range(7):
        out[NQ + j] = (1 if j == 0 else 2) * Pl[j] * C
    return out


MU = [masses(*lists[0]), masses(*lists[1])]
log("spectral masses of the two reference lists done")


def disk_bound(cl, dl):
    """sup over |t-u_j|<=1/6 of |density| , for j=1..6"""
    out = []
    ex = [(PI * n / 6).exp() for n in N0]
    for j in range(1, 7):
        u = fmpq(2 * j - 1, 12)
        sc = sum((abs(cl[i]) * ex[i] for i in range(len(N0))), arb(0))
        sd = sum((abs(dl[i]) * ex[i] for i in range(len(N0))), arb(0))
        fc = sum((abs(Pl[l]) * arb(fmpq(l, 6) - u + fmpq(1, 6)) for l in range(j, 7)), arb(0))
        fd = sum((abs(Pl[l]) for l in range(j, 7)), arb(0))
        out.append(2 * PI * (PI * fc * sc + fd * sd))
    return out


BD = [sum(disk_bound(l[0], l[1]), arb(0)) for l in lists]
norms = [sum((abs(x) for x in l[0]), arb(0)) + sum((abs(x) for x in l[1]), arb(0)) for l in lists]   # without C
Cabs = [abs(l[2]) for l in lists]
log("reference l1 norms (without constant):", norms[0].str(8), norms[1].str(8), " constants:", Cabs[0].str(5), Cabs[1].str(5))

# Taylor matrices
K = args.K
LAM = [lam_of(t) for t in TP]
ZZ = [z_of(t) for t in TP]


def taylor_matrix(vals, lead):
    rows = []
    cur = list(lead)
    for k in range(K + 1):
        rows.append(cur)
        cur = [cur[q] * vals[q] / (k + 1) for q in range(NT)]
    return acb_mat(rows)


AM = taylor_matrix([I * PI * t for t in TP], [acb(1)] * NT)
BM = taylor_matrix([I * PI * z for z in ZZ], LAM)
fact = [arb(1)]
for k in range(1, K + 8):
    fact.append(fact[-1] * k)

DELTA = None          # l1 bound for (exact lists) - (reference lists); set after the correction estimate


def H_taylor(c, errors=True):
    """Taylor coefficients at c (exact rational >= 0) of H1, H2 (reference lists), with balls widened by the
    quadrature error and, if errors, by the correction to the exact lists."""
    ca = arb(c)
    e1 = [(I * PI * t * ca).exp() for t in TP]
    e2 = [(I * PI * z * ca).exp() for z in ZZ]
    va = acb_mat([[MU[0][q] * e1[q], MU[1][q] * e1[q]] for q in range(NT)])
    vb = acb_mat([[MU[1][q] * e2[q], MU[0][q] * e2[q]] for q in range(NT)])
    A1 = AM * va
    B1 = BM * vb
    out = [[], []]
    ea, eb = (PI * ca / 6).exp(), (arb("0.081") * PI * ca).exp()
    for k in range(K + 1):
        pa = (PI * arb(fmpq(13, 12))) ** k / fact[k]
        pb = 5 * (arb("6.2") * PI) ** k / fact[k]
        trunc = (PI ** k + 3 * (3 * PI) ** k) * 36 * DELTA / fact[k] if errors else arb(0)
        for i in range(2):
            err = quad_base * (pa * ea * BD[i] + pb * eb * BD[1 - i]) + trunc
            out[i].append(A1[k, i].real + B1[k, i].real + arb(0, err.abs_upper()))
    return out


# ---------------------------------------------------------------- finite block  D = - J K  (positive nodes <= M)
W_rows = []
for q in range(NQ):
    j = JQ[q]
    row = []
    for i, n in enumerate(nodes):
        row.append(2 * PI * WQ[q] * phase[q][i + 1] * (-PI * beta[j, n] + TQ[q] * PI * alpha[j, n]))
    for i, n in enumerate(nodes):
        row.append(2 * PI * WQ[q] * phase[q][i + 1] * I * alpha[j, n])
    W_rows.append(row)
KV = []
for mm in nodes:
    KV.append([LAM[q] * (I * PI * ZZ[q] * mm).exp() for q in range(NQ)])
KD = [[KV[r][q] * I * PI * ZZ[q] for q in range(NQ)] for r in range(NN)]
Wm = acb_mat(W_rows)
log("finite-block mass matrix built")
KWv = acb_mat(KV) * Wm
KWd = acb_mat(KD) * Wm
log("finite-block products done")
Dm = arb_mat(2 * NN, 2 * NN)
ex_n = [(PI * n / 6).exp() for n in nodes]
for r, mm in enumerate(nodes):
    Qa, Da = QD[mm % 12]
    em = (arb("0.081") * PI * mm).exp()
    for col in range(2 * NN):
        err = quad_base * 6 * 5 * 220 * ex_n[col % NN] * em
        v = KWv[r, col].real + arb(0, err.abs_upper())
        dv = KWd[r, col].real + arb(0, (err * arb("6.2") * PI).abs_upper())
        Dm[r, col] = -v / Qa
        Dm[NN + r, col] = -(dv - Da * v) / Qa
del W_rows, Wm, KWv, KWd, KV, KD
Id = arb_mat(2 * NN, 2 * NN)
for i in range(2 * NN):
    Id[i, i] = 1


def col_norm(Mx):
    n = Mx.nrows()
    best = arb(0)
    for c in range(Mx.ncols()):
        s = sum((abs(Mx[r, c]) for r in range(n)), arb(0))
        s = s.upper()
        if s > best:
            best = s
    return best


Rp = (Id - Dm).inv()
Rm = (Id + Dm).inv()
NORM_INV = (col_norm(Rp) + col_norm(Rm)).upper()
require(NORM_INV.is_finite() and NORM_INV < 1000, "finite block inverse")
log("||L_FF^-1||_1 <=", NORM_INV.str(10))


# ---------------------------------------------------------------- residual and correction
def Upsilon(r, w, c):
    return (800 * (w + c) * (-arb("0.70") * r).exp() / (1 - (-arb("0.70")).exp())
            + arb("5.3") * (arb("2.54") * w / r + 2 * c) * (-arb("0.187") * r).exp() / (1 - (-arb("0.187")).exp()))


# ---------------------------------------------------------------- targets
def binom(n, k):
    return arb(fmpq(__import__("math").comb(n, k)))


# L(s) = sum coef * s^{-q}  with V_S(s) = e^{-tau0 s} L(s)
LT = []
for coef, p in ((Aa, P_), (-Ba, Qx)):
    for j in range(p):
        LT.append((coef * tau0 ** j / fact[j], p - j))
VT = [(Aa, P_), (-Ba, Qx)]          # V^_L(y) = kappa * sum coef tau0^{p-1}/(p-1)! E_p(kappa^2 y/tau0)


def fac_(k):
    while len(fact) <= k:
        fact.append(fact[-1] * len(fact))
    return fact[k]


fac_(64)


def L_coeff(x, l):
    """l-th Taylor coefficient of L at x"""
    return sum((co * binom(q + l - 1, l) * x ** (-q - l) for co, q in LT), arb(0)) * (-1) ** l


def L_coeff_abs(x, l):
    return sum((abs(co) * binom(q + l - 1, l) * x ** (-q - l) for co, q in LT), arb(0))


def T1_taylor(c, rho, order):
    """coefficients t_0..t_order of e^{pi h s}V_S(s) at c and the Lagrange bound on |sum_{k>order}| on [c-rho,c+rho]"""
    ca, r = arb(c), arb(rho)
    e0 = (-rate1 * ca).exp()
    E = [e0 * (-rate1) ** j / fac_(j) for j in range(order + 1)]
    Lc = [L_coeff(ca, l) for l in range(order + 1)]
    t = [sum((E[j] * Lc[k - j] for j in range(k + 1)), arb(0)) for k in range(order + 1)]
    lo = ca - r
    require(lo > 0, "target Taylor cell touches 0")
    el = (-rate1 * lo).exp()
    n1 = order + 1
    rem = sum((el * rate1 ** j / fac_(j) * L_coeff_abs(lo, n1 - j) for j in range(n1 + 1)), arb(0)) * r ** n1
    return t, rem.upper()


def En_table(z, pmax, pmin):
    """E_p(z) for p = pmax down to pmin (z>0); E_0 = e^-z/z, E_{-m} = (e^-z + m E_{-m+1})/z"""
    out = {}
    for p in range(1, pmax + 1):
        out[p] = z.expint(p)
    out[0] = (-z).exp() / z
    for mm in range(1, -pmin + 1):
        out[-mm] = ((-z).exp() + mm * out[-mm + 1]) / z
    return out


def T2_taylor(c, rho, order):
    """same for  T2(y) = - e^{pi h y} V^_L(y)"""
    ca, r = arb(c), arb(rho)
    lo = ca - r
    require(lo > 0, "dual target Taylor cell touches 0")
    lamz = kappa ** 2 / tau0
    n1 = order + 1
    pmin = Qx - n1
    E0 = En_table(lamz * ca, P_, pmin)
    El = En_table(lamz * lo, P_, pmin)

    def vcoef(tab, l, absv):
        s = arb(0)
        for co, p in VT:
            c_ = abs(co) if absv else co
            s += c_ * tau0 ** (p - 1) / fac_(p - 1) * tab[p - l]
        s *= kappa * lamz ** l / fac_(l)
        return s if absv else s * (-1) ** l

    ex0 = (PI * hh * ca).exp()
    E = [ex0 * (PI * hh) ** j / fac_(j) for j in range(order + 1)]
    V = [vcoef(E0, l, False) for l in range(order + 1)]
    t = [-sum((E[j] * V[k - j] for j in range(k + 1)), arb(0)) for k in range(order + 1)]
    exh = (PI * hh * (ca + r)).exp()
    rem = sum((exh * (PI * hh) ** j / fac_(j) * vcoef(El, n1 - j, True) for j in range(n1 + 1)), arb(0)) * r ** n1
    return t, rem.upper()


# residual at the finite nodes and error bound
resF = arb(0)
tail_target = arb(0)
log("computing residuals at the finite nodes")
for mm in nodes:
    H = H_taylor(mm, errors=False)
    Qa, Da = QD[mm % 12]
    for i, fn in enumerate((T1_taylor, T2_taylor)):
        t, _ = fn(mm, fmpq(1, 1000), 1)
        r0 = (t[0] - H[i][0]) / Qa
        r1 = (t[1] - H[i][1] - Da * (t[0] - H[i][0])) / Qa
        resF += abs(r0) + abs(r1)
resF = resF.upper()
# targets beyond M
CT1 = sum((abs(co) for co, q in LT), arb(0))
CT1d = sum((abs(co) * q for co, q in LT), arb(0))
lamz = kappa ** 2 / tau0
CV = sum((kappa * abs(co) * tau0 ** (p - 1) / fac_(p - 1) for co, p in VT), arb(0))
for rate, T, Td in ((rate1, CT1, rate1 * CT1 + CT1d), (rate2, CV, PI * hh * CV + lamz * CV)):
    geo = (-rate * (M + 1)).exp() / (1 - (-rate).exp())
    tail_target += (arb("3.12") * T + Td) / Qmin * geo
W_all = norms[0] + norms[1]
C_all = Cabs[0] + Cabs[1]
resT = (tail_target + Upsilon(M + 1, W_all, C_all)).upper()
dlt = Upsilon(M + 1, arb(1), arb(0)).upper()
S_FT = arb(4000)
NI = NORM_INV
denom = 1 - dlt - dlt * NI * S_FT
require(denom > arb("0.5"), "Schur complement not small")
uT = ((resT + dlt * NI * resF) / denom).upper()
uF = (NI * (resF + S_FT * uT)).upper()
DELTA = (uF + uT).upper()
log(f"residual: finite {resF.str(5)}  tail {resT.str(5)}  delta {dlt.str(5)}")
log(f"l1 distance of exact lists from reference lists <= {DELTA.str(5)}")
require(DELTA < arb("1e-4"), "correction too large")

# consistency (not needed logically: both identities are theorems for the exact solution)
H = H_taylor(0, errors=False)
VL0 = Aa * tau0 ** P_ / fac_(P_) - Ba * tau0 ** Qx / fac_(Qx)
V0hat = kappa * (Aa * tau0 ** (P_ - 1) / fac_(P_ - 1) / (P_ - 1) - Ba * tau0 ** (Qx - 1) / fac_(Qx - 1) / (Qx - 1))
chk1 = H[0][0] + VL0 + 2 * e_tri
chk2 = H[1][0] + V0hat
log(f"consistency (reference lists): h(0)+2e_tri = {chk1.str(5)},  h^(0) = {chk2.str(5)}")
require(chk1.abs_upper() < arb("1e-6") and chk2.abs_upper() < arb("1e-6"), "consistency identities")

# full norms of the exact lists
w_tot = W_all + DELTA
V_i = [36 * (norms[i] + DELTA) + 25 * Cabs[i] for i in range(2)]


def rem_H(i, rho, der):
    """bound on the Taylor remainder (order K) of H_{i+1} (der=0) or its second derivative (der=2)"""
    r = arb(rho)
    n0_ = K + 1 - der
    f = (PI ** der * (PI * r) ** n0_ * V_i[i] + 3 * (3 * PI) ** der * (3 * PI * r) ** n0_ * V_i[1 - i]) / fac_(n0_)
    q = 3 * PI * r / (n0_ + 1)
    require(q < arb("0.5"), "remainder ratio")
    return (f / (1 - q)).upper()


def F_taylor(side, c, rho):
    H = H_taylor(c)[side]
    if side == 0:
        t, rt = T1_taylor(c, rho, K)
        return [t[k] - H[k] for k in range(K + 1)], rt
    t, rt = T2_taylor(c, rho, K)
    return [H[k] - t[k] for k in range(K + 1)], rt


def lower_value(f, rt, side, rho):
    r = arb(rho)
    s = arb(0)
    p = arb(1)
    for k in range(1, K + 1):
        p *= r
        s += abs(f[k]) * p
    return (f[0] - s - rt - rem_H(side, rho, 0)).lower()


def lower_second(f, rt, side, rho):
    r = arb(rho)
    s = arb(0)
    p = arb(1)
    for k in range(3, K + 1):
        p *= r
        s += k * (k - 1) * abs(f[k]) * p
    return (2 * f[2] - s - rt * (K + 1) * K / r ** 2 - rem_H(side, rho, 2)).lower()


s_star = fmpq(179, 2)
node_low = [n for n in nodes if n <= 88]
RHO = fmpq(1, 8)
stats = [dict(node=0, reg=0, minnode=None, minreg=None) for _ in range(2)]


def check_node(side, mm, rho, depth=0):
    f, rt = F_taylor(side, mm, rho)
    lb = lower_second(f, rt, side, rho)
    if lb > 0:
        st = stats[side]
        st["node"] += 1
        if st["minnode"] is None or lb < st["minnode"][0]:
            st["minnode"] = (lb, mm)
        return rho
    require(depth < 4, f"side {side+1}: second derivative not certified near node {mm}")
    if depth >= 4:
        return rho
    return check_node(side, mm, rho / 2, depth + 1)


def check_regular(side, lo, hi):
    stack = [(lo, hi)]
    while stack:
        lo, hi = stack.pop()
        c, rho = (lo + hi) / 2, (hi - lo) / 2
        if rho > RHO or rho > c / 6:
            stack += [(lo, c), (c, hi)]
            continue
        f, rt = F_taylor(side, c, rho)
        lb = lower_value(f, rt, side, rho)
        if lb > 0:
            st = stats[side]
            st["reg"] += 1
            if st["minreg"] is None or lb < st["minreg"][0]:
                st["minreg"] = (lb, c)
            continue
        require(not (f[0] < 0), f"side {side+1}: NEGATIVE value at {float(c.p)/float(c.q):.6f}")
        require(rho > fmpq(1, 2 ** 16), f"side {side+1}: cell not certified near {float(c.p)/float(c.q):.6f}")
        if f[0] < 0 or rho <= fmpq(1, 2 ** 16):
            continue
        stack += [(lo, c), (c, hi)]


# --- origin
s_a = fmpq(1, 5)
# direct side on (0, s_a]:  V_S(s) >= s^-P [Aa Q(P, tau0 s_a) - Ba s_a^{P-Q}] >= s_a^-P [...] , e^{pi h s} >= 1
sup_H1 = (V_i[0] + 3 * V_i[1]).upper()
while True:
    sa = arb(s_a)
    reg_P = sum(((tau0 * sa) ** j / fac_(j) for j in range(P_)), arb(0)) * (-tau0 * sa).exp()
    inner = Aa * reg_P - Ba * sa ** (P_ - Qx)
    T1_low = inner * sa ** (-P_)
    if (inner > 0 and T1_low > sup_H1) or s_a < fmpq(1, 100):
        break
    s_a = s_a * fmpq(4, 5)
require(inner > 0 and T1_low > sup_H1, "direct side near 0")
log(f"F1 > 0 on (0, {s_a}]:  target >= {T1_low.lower().str(6)} > sup|H1| <= {sup_H1.str(6)}")
# dual side on [0, y1]: F2(0)=0 (theorem) and F2' > 0
y1 = fmpq(1, 256)


def origin_bound(y1):
    H = H_taylor(0)[1]
    r = arb(y1)
    s_ = arb(0)
    for k in range(2, K + 1):
        s_ += k * abs(H[k]) * r ** (k - 1)
    # sum_{k>K} k |h_k| r^{k-1} <= (9 pi V_1 (3 pi r)^K + pi V_2 (pi r)^K)/K! * 1/(1 - 3 pi r/(K+1))
    remd = (9 * PI * V_i[0] * (3 * PI * r) ** K + PI * V_i[1] * (PI * r) ** K) / fac_(K) * 2
    require(3 * PI * r / (K + 1) < arb("0.5"), "remainder ratio at origin")
    H2p = H[1] - s_ - remd
    z1 = kappa ** 2 * r / tau0


    # lower bounds only: E_p(z) decreases in z, so E_p(z) >= E_p(z1) and (p >= 2) E_p(z) <= E_p(0) = 1/(p-1).
    # E_1 (n = 4) is unbounded at 0; it only ever appears with a positive coefficient.
    def lower_term(coef, p):
        if coef > 0:
            return coef * z1.expint(p)
        require(coef < 0 and p >= 2, "cannot bound singular term")
        return coef / (p - 1)


    Vv = sum((lower_term(kappa * co * tau0 ** (p - 1) / fac_(p - 1), p) for co, p in VT), arb(0))
    Vd = sum((lower_term(-kappa * co * tau0 ** (p - 1) / fac_(p - 1) * (kappa ** 2 / tau0), p - 1) for co, p in VT), arb(0))
    val = Vd + PI * hh * Vv                       # lower bound for V^' + pi h V^ on [0, y1]
    if not val > 0:
        val = val * (PI * hh * r).exp()
    F2p = H2p + val
    return F2p


F2p = origin_bound(y1)
require(F2p.lower() > 0, f"dual side near 0 (derivative enclosure {F2p.str(5)})")
log(f"F2' > 0 on [0, 1/256]:  lower bound {F2p.lower().str(6)}")

# --- node cells and regular cells
for side, start in ((0, s_a), (1, y1)):
    prev = start
    for mm in node_low:
        rho = check_node(side, mm, RHO)
        check_regular(side, prev, mm - rho)
        prev = mm + rho
    check_regular(side, prev, s_star)
    st = stats[side]
    log(f"F{side+1}: {st['node']} node cells (min F'' lower bound {st['minnode'][0].str(4)} at node {st['minnode'][1]}), "
        f"{st['reg']} regular cells (min lower bound {st['minreg'][0].str(4)} at {float(st['minreg'][1].p)/float(st['minreg'][1].q):.4f})")

# --- tail s >= s_star
ss = arb(s_star)
low_idx = [i for i, n in enumerate(N0) if n <= 88]
high_idx = [i for i, n in enumerate(N0) if n > 88]
high = DELTA
for l in lists:
    high += sum((abs(l[0][i]) + abs(l[1][i]) for i in high_idx), arb(0))
direct = PI ** 2 * 36 * high
transf = (3 * (3 * PI) ** 2 * (36 * w_tot + 25 * C_all) * (-arb("0.70") * ss).exp()
          + arb("1.25") * (arb("1.32") * PI) ** 2 * (arb("2.54") * w_tot / ss + 2 * C_all) * (-arb("0.187") * ss).exp())
tg1 = (-rate1 * ss).exp() * (rate1 ** 2 * L_coeff_abs(ss, 0) + 2 * rate1 * L_coeff_abs(ss, 1) + 2 * L_coeff_abs(ss, 2))
zz = lamz * ss
tg2 = (-rate2 * ss).exp() / zz * sum((kappa * abs(co) * tau0 ** (p - 1) / fac_(p - 1) for co, p in VT), arb(0)) * (PI * hh + lamz) ** 2
for i, sig in ((0, -1), (1, 1)):
    c_, d_, C = lists[i]
    Rmin = sig * C - sum((abs(c_[k]) / (ss - N0[k]) ** 2 + abs(d_[k]) / (ss - N0[k]) for k in low_idx), arb(0)) - DELTA * fmpq(2, 3)
    Z2 = direct + transf + (tg1 if i == 0 else tg2)
    require(arb("0.68") * Rmin > Z2 / 2, f"tail side {i+1}")
    log(f"tail F{i+1}: sigma R_low >= {Rmin.lower().str(6)},  |Z''| <= {Z2.upper().str(6)},  0.68*R - |Z''|/2 >= {(arb('0.68')*Rmin - Z2/2).lower().str(6)}")

if FAILS:
    print("VERIFICATION FAILED:", len(FAILS), "failures")
    sys.exit(1)
log(f"h(0) = -2 e_tri = {(-2*e_tri).str(30)}")
log("ALL CHECKS PASSED")

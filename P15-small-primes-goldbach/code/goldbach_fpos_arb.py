"""goldbach_fpos_arb.py - second verification of Proposition 7.6: F(L) > 0 for every L = log N >= 41.614,
in ball arithmetic (Arb through python-flint, 128 bits).

Written independently of the first program (goldbach_fpos_interval.py) from the description of F in Section 7 and
Appendix A; no code of the first program is used. Its only input from the first program is the file
../results/goldbach_fpos_interval.json, read for the reported point comparison below (not for the verdict).

Function. F = main - E_cmp - E_WW - E_minor - E_box - E_long - E_pp_m - E_pp_n in units U*N, the bounds of
Lemmas 7.1-7.5 with the specifications of Appendix A: T = 4.16 for the minor arcs (at (Q0, 2 pi)), T = 4.15 for
the boxes (at (K, 2 pi)), T = 10 for B_zeta (profile omega^2, q = 1, lambda = 0, times UP); UP = 1 + 1e-6,
DN = 1 - 1e-6. 2 C_2 enters F as the floor 1.32032 of Lemma 7.3; this program's own lower bound is checked to
exceed it. A0 = 3296.76, A1 = 10^7.5, c = 8, kappa0 = 0.8, kappa1 = 13/15, a = log 1.5, s = 2 pi / a.
E_long (Lemma 7.4): sqrt(Y) = sqrt(P2(1+log K)) M_K + sqrt(P1(1+log K)) log K ||w||_2 U^{1/2},
M_K = UP(Z_L + Z_H) + (eps_N + log K) ||w||_2 U^{1/2}, E_long = sqrt(Y) sqrt(X2).
Band sum of Z_H: j < 12 explicitly; j >= 12 by a closed-form majorant (WA_j <= ||w''||_1/(kappa0 c 2^j)^2,
N_j <= 2^j (b0 + b1 j), W_j <= g0 + g1 j, and for j >= J: (b0 + b1 j) <= j (b0/J + b1) etc., summed in closed
form with r = 2^{-3/2} and r = 1/2).

Constants. w, omega as exact rational polynomials (flint fmpq_poly). Polynomial integrals exact (fmpq).
Integrals with log t, 1/t, t^{-1/2}: rigorous Arb integration (acb.integral). L1 norms of derivatives: partition
at every root of v^(A) (complex root balls meeting [a, b]), sum |v^(A-1)(r_i+1) - v^(A-1)(r_i)| in ball
arithmetic. Autocorrelation c(delta) built exactly as a polynomial and evaluated in ball arithmetic on the delta
ball (no monotonicity of c is used). Euler products: primes p <= 2*10^6, ball products, tails by
sum_{n > P} n^s/(n-1)^2 <= (P/(P-1))^2 P^{s-1}/(1-s), P1: 1/P, P2: 2/(P-1), 2C2: (1/(P-1) + 1/P)/2.

Cells: uniform cells with exact rational endpoints, width 1/500 on [41.614, 43], 1/100 on [43, 60], 1/20 on
[60, 200], 1/5 on [200, 1000]; on a cell, F is evaluated in natural variables with L = the ball hull of the cell
(plain interval extension, no monotonicity assumption); a cell whose lower bound is <= 0 is bisected, depth <= 20.

Tail. For L >= L*, ten variables y = 1/L, y1 = 1/l, z = log l/l, u = 1/(L l), y3 = l/L, nu = e^{-L/2},
nu3 = e^{-L/6}, delta = U/N, eta = L^2 nu, xi = 1/log log K are positive and non-increasing on [41, inf);
F(L) = Phi(v(L)) identically; Phi is evaluated on the box prod [0, v_i(L*)]. Run at L* = 1000 and at L* = 42.83.
Every square-root argument, and the products kappa_Q y3, kappa_U y3, is intersected with [0, inf) before use:
each is >= 0 at every realised L, and midpoint-radius products of wide nonnegative balls otherwise get negative
lower ends.

REGISTERED pass rule (fixed before the first run): every final cell on [41.614, 1000] has lower bound of F > 0
(no exceptions), the cells cover [41.614, 1000] without gaps, and both tail lower bounds (L* = 1000, L* = 42.83)
are > 0. The verdict is the last line of the .txt output: "PASS: True".
Reported only: min F_lo and min F_lo/main_hi over cells and where; point values of every term at
L = 41.6137, log(4e18), 50, 100, 1000 against the first program's enclosures (agreement means: the point value
lies in the first program's enclosure, or differs by < 1e-9 relative); the identity Phi(v(L)) = F(L) at points.

Usage: python -X utf8 goldbach_fpos_arb.py [--smoke]
Writes ../results/goldbach_fpos_arb.{txt,json} and goldbach_fpos_arb_cells.csv (--smoke: constants, points and
tails only, to goldbach_fpos_arb_smoke.{txt,json}). Single thread. Runtime about 10 seconds.
"""
import json, math, os, sys, time
import numpy as np
from flint import arb, acb, fmpq, fmpq_poly, ctx

PREC = 128
ctx.prec = PREC
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")

Q = fmpq
def A(x):
    """exact rational -> arb"""
    return arb(x) if not isinstance(x, tuple) else arb(Q(*x))

PI = arb.pi()
LOG2 = arb(2).log()
UP = A((1000001, 1000000))
DN = A((999999, 1000000))
C1 = A((399, 1000))
C2 = A((5338, 1000))
RS_PHI = A((250637, 100000))
RS_TH = A((101624, 100000))
RS_PSI = A((103883, 100000))
A0 = A((329676, 100))
A1 = arb(10) ** 7 * arb(10).sqrt()
a0 = A0.log()
a1 = A1.log()
CC = arb(8)
KAP0 = A((4, 5))
KAP1 = A((5, 3)) - KAP0
AF = A((3, 2)).log()          # Fejer width a = log 1.5
SF = 2 * PI / AF              # s = 2 pi / a
EG = arb.const_euler().exp()
LOG06 = A((3, 5)).log()
SQ06 = A((3, 5)).sqrt()
L2PI = (2 * PI).log()
L2PIE = L2PI + 1
T_MINOR = A((416, 100))
T_BOX = A((415, 100))
T_ZETA = arb(10)


# ---------------------------------------------------------------- polynomials and norms
def peval(p, x):
    """Horner evaluation of an fmpq_poly at an arb ball."""
    cs = p.coeffs()
    r = arb(0)
    for c in reversed(cs):
        r = r * x + arb(c)
    return r


def pint(p, a, b):
    """exact integral of an fmpq_poly over [a, b] (fmpq endpoints)"""
    P = p.integral()
    return P(b) - P(a)


def aint(f, a, b):
    """rigorous integral of a function analytic near [a, b] (f takes acb, analytic flag)."""
    r = acb.integral(f, acb(arb(a)), acb(arb(b)))
    assert abs(r.imag.mid()) < 1e-30 or r.imag.contains(0)
    return r.real


def l1_deriv(F, f, a, b):
    """int_a^b |f| where F' = f (polynomial f; F any callable on arb). Partition at all roots of f in [a, b]."""
    pts = [arb(a)]
    ra, rb = arb(a), arb(b)
    roots = []
    for r, m in f.complex_roots():
        if r.imag.contains(0) and r.real.overlaps(ra.union(rb)):
            roots.append(r.real)
    roots.sort(key=lambda x: float(x.mid()))
    pts += roots + [arb(b)]
    tot = arb(0)
    for p0, p1 in zip(pts[:-1], pts[1:]):
        tot += abs(F(p1) - F(p0))
    return tot


def profile_norms(v, a, b, dmax=0):
    t = fmpq_poly([0, 1])
    dv = v.derivative()
    g = t * dv + v / 2            # t v' + v/2
    n = {}
    n["int"] = arb(pint(v, a, b))
    n["n0"] = arb(pint(v * v, a, b))
    n["n1"] = arb(pint(g * g, a, b))
    n["n2"] = arb(pint(t * t * v * v, a, b))
    vv = v * v
    tvv = t * t * v * v

    def ev(p, x):  # fmpq_poly at acb
        cs = p.coeffs()
        r = acb(0)
        for c in reversed(cs):
            r = r * x + acb(arb(c))
        return r
    n["n3"] = aint(lambda x, an: x.log(analytic=an) ** 2 * ev(vv, x), a, b)
    n["n4"] = aint(lambda x, an: (ev(v, x) + x.log(analytic=an) * ev(g, x)) ** 2, a, b)
    n["n5"] = aint(lambda x, an: x.log(analytic=an) ** 2 * ev(tvv, x), a, b)
    n["h1"] = aint(lambda x, an: ev(v, x) / x.sqrt(analytic=an), a, b)
    n["inv"] = aint(lambda x, an: ev(v, x) / x, a, b)
    d = v
    for k in range(1, dmax + 1):
        dprev = d
        d = d.derivative()
        n["d%d" % k] = l1_deriv(lambda x, P=dprev: peval(P, x), d, a, b)
    return n


def autocorr(Om):
    """c(delta) = int omega(t) omega(t + delta) dt for 0 <= delta <= 1/5, omega(t) = Om(10t - 5), as fmpq_poly.
    G(D) = int_{-1}^{1-D} Om(y) Om(y + D) dy = sum_k D^k/k! [F_k(1 - D) - F_k(-1)], F_k' = Om Om^(k)."""
    D = fmpq_poly([0, 1])
    G = fmpq_poly([0])
    dk = Om
    fact = 1
    for k in range(0, Om.degree() + 1):
        if k > 0:
            dk = dk.derivative()
            fact *= k
        Fk = (Om * dk).integral()
        G += D ** k * (Fk(fmpq_poly([1, -1])) - Fk(Q(-1))) / fact
    c = G(fmpq_poly([0, 10])) / 10
    return c


def euler(P=2_000_000):
    s = np.ones(P + 1, dtype=bool); s[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    ps = np.nonzero(s)[0].tolist()
    out = {}
    one = arb(1)
    prodR = {k: arb(1) for k in ("0", "1/2", "3/4", "9/10")}
    p1 = arb(1); p2 = arb(1); c2 = arb(1)
    for p in ps:
        ap = arb(p)
        pm1sq = arb((p - 1) * (p - 1))
        sq = ap.sqrt()
        prodR["0"] *= one + one / pm1sq
        prodR["1/2"] *= one + sq / pm1sq
        prodR["3/4"] *= one + sq * sq.sqrt() / pm1sq
        prodR["9/10"] *= one + (A((9, 10)) * ap.log()).exp() / pm1sq
        p1 *= one + A((1, p * (p - 1)))
        p2 *= one + A((2 * p - 1, p * (p - 1) ** 2))
        if p > 2:
            c2 *= one - one / pm1sq
    AP = arb(P)
    fac = (AP / (AP - 1)) ** 2
    for k, sig in (("0", A((0, 1))), ("1/2", A((1, 2))), ("3/4", A((3, 4))), ("9/10", A((9, 10)))):
        tail = fac * (AP ** (sig - 1) if k != "0" else one / AP) / (1 - sig)
        out["R" + k] = prodR[k] * tail.exp()
    out["P1"] = p1 * (one / AP).exp()
    out["P2"] = p2 * (2 / (AP - 1)).exp()
    out["2C2_own"] = 2 * c2 * (-(one / (AP - 1) + one / AP) / 2).exp()
    # F uses the floor 2C2 >= 1.32032 of Lemma 7.3; this program's own bound must exceed it
    assert out["2C2_own"].lower() >= A((132032, 100000))
    out["2C2"] = A((132032, 100000))
    out["P"] = P
    return out


def constants():
    t = fmpq_poly([0, 1])
    X = fmpq_poly([1, 0, 0, 0, -1])            # 1 - x^4
    W = X * X
    w = W(fmpq_poly([Q(-5, 3), Q(8, 3)]))
    Y = fmpq_poly([1, 0, -1])
    Om = Y * Y * Y
    om = Om(fmpq_poly([-5, 10]))
    om2 = om * om
    nw = profile_norms(w, Q(1, 4), Q(1), dmax=2)
    no = profile_norms(om, Q(2, 5), Q(3, 5), dmax=3)
    nP = profile_norms(om2, Q(2, 5), Q(3, 5), dmax=0)
    no["d1sq"] = arb(pint(om.derivative() ** 2, Q(2, 5), Q(3, 5)))
    # a = omega s^{-1/2}
    d1 = om.derivative(); d2 = d1.derivative()
    p1 = t * d1 - om / 2                       # a' = s^{-3/2} p1
    p2 = t * t * d2 - t * d1 + om * Q(3, 4)    # a'' = s^{-5/2} p2
    a_f = lambda x: peval(om, x) / x.sqrt()
    a1_f = lambda x: peval(p1, x) / (x * x.sqrt())
    ia = {"a0": nP["h1"] * 0 + no["h1"],
          "a1": l1_deriv(a_f, p1, Q(2, 5), Q(3, 5)),
          "a2": l1_deriv(a1_f, p2, Q(2, 5), Q(3, 5))}
    C2ibp = ia["a2"] / KAP1 ** 2 + A((75, 4)) * ia["a1"] / KAP1 ** 3 + ia["a0"] * (A((125, 4)) / KAP1 ** 3 + A((1875, 16)) / KAP1 ** 4)
    cpoly = autocorr(Om)
    ep = euler()
    # B_zeta (Lemma 7.1): the bound B of Lemma 2.3, q = 1, lambda = 0, profile omega^2, T = 10, times UP
    BZ = UP * Bbound(arb(0), arb(0), T_ZETA, nP)
    return {"w": w, "om": om, "nw": nw, "no": no, "nP": nP, "ia": ia, "C2ibp": C2ibp, "cpoly": cpoly,
            "ep": ep, "BZ": BZ}


def nn(x):
    """x intersected with [0, inf): valid wherever the true quantity is >= 0 at every realised L (midpoint-radius
    arithmetic can push the lower end of a product of wide nonnegative balls below 0)."""
    return x.nonnegative_part()


def rs(x):
    """sqrt of a quantity that is >= 0 at every realised L (sum of squares, zero-count bounds, positive factors)."""
    return x.nonnegative_part().sqrt()


# ---------------------------------------------------------------- Lemma 2.3 (B) and Lemma 6.1 (Delta_G), natural form
def Bbound(logq, lam, T, nm):
    E1 = C1 * logq + C2
    N1 = arb(0).max((logq - L2PIE) / PI + E1)
    head = 2 * nm["h1"] * (N1 + 2 * E1)
    Lam = logq + T.log() - L2PI
    Im = 2 * T / PI ** 2 * (PI * Lam ** 2 / 2 + PI ** 3 / 8)
    IE = 2 * T * (PI * (C1 * (logq + T.log()) + C2) ** 2 / 2 + C1 ** 2 * PI ** 3 / 8)
    f1 = 2 * PI * (nm["n0"] + (nm["n1"] + lam ** 2 * nm["n2"]) / T ** 2)
    f2 = 2 * PI * (nm["n3"] + (nm["n4"] + lam ** 2 * nm["n5"]) / T ** 2)
    return head + rs(Im * f1) + rs(IE * f2)


def DeltaG_over_U(logq, lam, T, logU, nw):
    iU = (-logU).exp()
    B = Bbound(logq, lam, T, nw)
    return 2 * logq * iU + UP / 2 * ((logq - logU) / 2).exp() * B + (logq / 2 - logU).exp() * (nw["inv"] + 8 * iU + 2 * logq)


def Wsum(logq, logT):
    E1 = C1 * logq + C2
    N1 = arb(0).max((logq - L2PIE) / PI + E1)
    lTs = logT + (SF * (-logT).exp()).log1p()
    return 2 * (N1 + E1) + SF / PI * (logq + lTs - L2PI) + 4 * (C1 * (logq + lTs) + C2)


JEXP = 12


def F_natural(L, S, detail=False):
    """F(L) in units UN; L an arb ball (point or cell hull)."""
    nw, no, ep = S["nw"], S["no"], S["ep"]
    l = L.log()
    lLl = l + l.log()
    logK = a0 + 2 * lLl
    logU = a1 + 4 * lLl
    logQ0 = logU - logK
    delta = (logU - L).exp()
    invN = (-L).exp()
    sqinvN = (-L / 2).exp()
    t = {}
    # main
    tails = [ep["R" + k] * (-sig * logK).exp() for k, sig in (("1/2", A((1, 2))), ("3/4", A((3, 4))), ("9/10", A((9, 10))))]
    m = tails[0].min(tails[1]).min(tails[2])
    S3 = ep["2C2"] - m
    Jw = nw["int"] * DN - nw["d2"] / 12 * (-2 * logU).exp()
    Jo = peval(S["cpoly"], delta) * DN - (no["d2"] + no["d1sq"]) / 6 * invN ** 2
    t["main"] = S3 * Jw * Jo
    PoN = (L + LOG06) * (no["n0"] * UP + sqinvN * S["BZ"] / 2 + invN)
    R0 = ep["R0"]
    cand = [no["d%d" % k] ** 2 * delta ** (2 * k - 1) / ((2 * PI) ** (2 * k) * (2 * k - 1)) for k in (1, 2, 3)]
    t["E_cmp"] = R0 * nw["int"] * 4 * (cand[0].min(cand[1]).min(cand[2]) + (no["d2"] / 4) ** 2 * invN ** 3)
    t["E_WW"] = R0 * nw["d2"] * (no["n0"] + invN) / 4 * (-2 * logU).exp()
    llK = logK.log()
    rK = EG * llK + RS_PHI / llK
    t["E_minor"] = (nw["int"] * rK * (-logK).exp() + DeltaG_over_U(logQ0, 2 * PI, T_MINOR, logU, nw)) * PoN
    t["E_box"] = DeltaG_over_U(logK, 2 * PI, T_BOX, logU, nw) * PoN
    # long primes
    logT1 = CC.log() + L - logU
    X = logK + logT1
    NLo = CC / PI * (X - L2PIE) + (C1 * X + C2) * delta
    pa = PI ** 2 / 4 * AF
    ZL = nw["int"] * rs(pa * NLo * Wsum(logK, logT1))
    ZH = arb(0)
    sqn0 = nw["n0"].sqrt()
    for j in range(JEXP):
        nBo = CC * 2 ** j / PI * (X + (j + 2) * LOG2 - L2PIE) + 2 * (C1 * (X + (j + 1) * LOG2) + C2) * delta
        x = KAP0 * CC * 2 ** j
        WA = nw["int"].min(nw["d1"] / x).min(nw["d2"] / x ** 2)
        ZH += WA * rs(pa * nBo * Wsum(logK, logT1 + (j + 1) * LOG2)) + sqn0 * S["C2ibp"] * nBo * delta / (CC ** 2 * 4 ** j)
    ZH += band_tail(X, logK, logT1, delta, S)
    epsN = no["d2"] / 4 * invN + no["inv"] + 3 * invN
    MK = UP * (ZL + ZH) + (epsN + logK) * sqn0 * sqinvN
    sqY = (ep["P2"] * (1 + logK)).sqrt() * MK + (ep["P1"] * (1 + logK)).sqrt() * logK * sqn0 * sqinvN
    X2oN = (rs(PoN) + rs(ep["P1"] * (1 + logK) * (no["n0"] * UP + invN))) ** 2
    t["E_long"] = sqY * rs(X2oN) * (-logU / 2).exp()
    Lg = L + LOG06
    t["E_pp_m"] = RS_TH * ((-logU / 2).exp() + logU / LOG2 * (-2 * logU / 3).exp()) * Lg * (A((1, 5)) + 2 * SQ06 * sqinvN * Lg ** 2 / (8 * PI))
    t["E_pp_n"] = 2 * RS_PSI * Lg * RS_TH * (SQ06 * sqinvN + L / LOG2 * (-2 * L / 3).exp())
    F = t["main"] - sum(v for k, v in t.items() if k.startswith("E_"))
    t["F"] = F
    if detail:
        t.update(ZL=ZL, ZH=ZH, MK=MK, PoN=PoN, S3=S3, delta=delta)
    return t


def band_tail(X, logK, logT1, delta, S, J=JEXP):
    """sum_{j >= J} of band terms (own majorant). X = log K + log T1 (natural or y-scaled form both linear)."""
    nw = S["nw"]
    b0 = CC / PI * arb(0).max(X - L2PIE + 2 * LOG2) + 2 * delta * (C1 * (X + LOG2) + C2)
    b1 = CC / PI * LOG2 + 2 * delta * C1 * LOG2
    g0 = Wsum(logK, logT1 + LOG2)                  # Ws at j = 0; log(T + s) <= (j)log2 + log(2T1 + s)
    g1 = (SF / PI + 4 * C1) * LOG2
    return _tail_sum(b0, b1, g0, g1, delta, S, J)


def _tail_sum(b0, b1, g0, g1, delta, S, J):
    nw = S["nw"]
    pa = PI ** 2 / 4 * AF
    Jb = arb(J)
    # for j >= J: (b0 + b1 j) <= j (b0/J + b1), (g0 + g1 j) <= j (g0/J + g1)
    B = b0 / Jb + b1
    G = g0 / Jb + g1
    r1 = 1 / (arb(2).sqrt() * 2)   # 2^{-3/2}
    r2 = A((1, 2))
    sj = lambda r: r ** J * (Jb * (1 - r) + r) / (1 - r) ** 2       # sum_{j>=J} j r^j
    # term1_j <= ||w''||_1/(kap0 c)^2 4^{-j} sqrt(pa 2^j j B j G) = coef * j * 2^{-3j/2}
    coef1 = nw["d2"] / (KAP0 * CC) ** 2 * rs(pa * B * G)
    # term2_j <= sqrt(n0) C2ibp delta / c^2 * 4^{-j} 2^j j B
    coef2 = nw["n0"].sqrt() * S["C2ibp"] * delta / CC ** 2 * B
    return coef1 * sj(r1) + coef2 * sj(r2)


# ---------------------------------------------------------------- tail form Phi(v)
def vars_at(L):
    l = L.log()
    LK = a0 + 2 * (l + l.log())
    return {"y": 1 / L, "y1": 1 / l, "z": l.log() / l, "u": 1 / (L * l), "y3": l / L, "nu": (-L / 2).exp(),
            "nu3": (-L / 6).exp(), "delta": (A1.log() + 4 * (l + l.log()) - L).exp(), "eta": L ** 2 * (-L / 2).exp(),
            "xi": 1 / LK.log()}


def box(v):
    return {k: arb(0).union(x).nonnegative_part() for k, x in v.items()}


def ppow(x, num, den):
    """x^(num/den) for a nonnegative ball x (monotone): [lower^e, upper^e]"""
    e = A((num, den))
    lo, hi = x.lower(), x.upper()
    f = lambda v: arb(0) if v <= 0 else (e * arb(v).log()).exp()
    return f(lo).union(f(hi)).nonnegative_part() if lo > 0 else arb(0).union(f(hi)).nonnegative_part()


def Phi(v, S, powv=None):
    """F expressed in the bounded variables v (balls). Identity: Phi(v(L)) = F_natural(L)."""
    nw, no, ep = S["nw"], S["no"], S["ep"]
    y, y1, z, u, y3, nu, nu3, dl, eta, xi = (v[k] for k in ("y", "y1", "z", "u", "y3", "nu", "nu3", "delta", "eta", "xi"))
    pw = powv if powv is not None else {}
    def P(name, x, num, den):
        return pw[name] if name in pw else ppow(x, num, den)
    kK = 2 + a0 * y1 + 2 * z
    kU = 4 + a1 * y1 + 4 * z
    kQ = 2 + (a1 - a0) * y1 + 2 * z
    t = {}
    # main
    cands = []
    for k, (n_, d_) in (("1/2", (1, 2)), ("3/4", (3, 4)), ("9/10", (9, 10))):
        cands.append(ep["R" + k] * (-A((n_, d_)) * a0).exp() * P("u2s" + k, u, 2 * n_, d_))
    S3 = ep["2C2"] - cands[0].min(cands[1]).min(cands[2])
    Jw = nw["int"] * DN - nw["d2"] / 12 / A1 ** 2 * u ** 8
    Jo = peval(S["cpoly"], dl) * DN - (no["d2"] + no["d1sq"]) / 6 * nu ** 4
    t["main"] = S3 * Jw * Jo
    g = 1 + y * LOG06
    p = no["n0"] * UP + S["BZ"] / 2 * nu + nu ** 2
    # L * DeltaG(q)/U, q with log q = l kq and q = cq (L l)^2
    def LDG(kq, cq, T):
        y1E1 = C1 * kq + C2 * y1
        y1N1 = arb(0).max((kq - y1 * L2PIE) / PI + y1E1)
        head = 2 * nw["h1"] * (y1N1 + 2 * y1E1)
        yLam = kq + y1 * (T.log() - L2PI)
        Im = 2 * T / PI ** 2 * (PI * yLam ** 2 / 2 + PI ** 3 / 8 * y1 ** 2)
        IE = 2 * T * (PI * (C1 * (kq + y1 * T.log()) + C2 * y1) ** 2 / 2 + C1 ** 2 * PI ** 3 / 8 * y1 ** 2)
        lam = 2 * PI
        f1 = 2 * PI * (nw["n0"] + (nw["n1"] + lam ** 2 * nw["n2"]) / T ** 2)
        f2 = 2 * PI * (nw["n3"] + (nw["n4"] + lam ** 2 * nw["n5"]) / T ** 2)
        y1B = head + rs(Im * f1) + rs(IE * f2)
        return (2 * kq * u ** 3 / A1 + UP / 2 * (cq / A1).sqrt() * y1B
                + cq.sqrt() / A1 * u ** 2 * (y1 * nw["inv"] + 8 * y1 * u ** 4 / A1 + 2 * kq))
    Lminor = nw["int"] * u / A0 * (EG * (z + y1 * kK.log()) + RS_PHI * y1 * xi) + LDG(kQ, A1 / A0, T_MINOR)
    t["E_minor"] = Lminor * g * p
    t["E_box"] = LDG(kK, A0, T_BOX) * g * p
    # long primes (everything times y)
    yX = y * CC.log() + 1 - nn(kQ * y3)                # y (log K + log T1)
    ylT1 = y * CC.log() + 1 - nn(kU * y3)              # y log T1
    def Wsy(k):                                     # y * Wsum(K, 2^k T1)
        yE1 = C1 * kK * y3 + C2 * y
        yN1 = arb(0).max((kK * y3 - y * L2PIE) / PI + yE1)
        ylTs = ylT1 + k * y * LOG2 + y * (SF * dl / (CC * 2 ** k)).log1p()
        return 2 * (yN1 + yE1) + SF / PI * (kK * y3 + ylTs - y * L2PI) + 4 * (C1 * (kK * y3 + ylTs) + C2 * y)
    NLoy = CC / PI * (yX - y * L2PIE) + dl * (C1 * yX + C2 * y)
    pa = PI ** 2 / 4 * AF
    ZLy = nw["int"] * rs(pa * NLoy * Wsy(0))
    ZHy = arb(0)
    sqn0 = nw["n0"].sqrt()
    for j in range(JEXP):
        nBoy = CC * 2 ** j / PI * (yX + (j + 2) * y * LOG2 - y * L2PIE) + 2 * (C1 * (yX + (j + 1) * y * LOG2) + C2 * y) * dl
        x = KAP0 * CC * 2 ** j
        WA = nw["int"].min(nw["d1"] / x).min(nw["d2"] / x ** 2)
        ZHy += WA * rs(pa * nBoy * Wsy(j + 1)) + sqn0 * S["C2ibp"] * nBoy * dl / (CC ** 2 * 4 ** j)
    b0 = CC / PI * arb(0).max(yX - y * L2PIE + 2 * y * LOG2) + 2 * dl * (C1 * (yX + y * LOG2) + C2 * y)
    b1 = CC / PI * y * LOG2 + 2 * dl * C1 * y * LOG2
    g0 = Wsy(1)
    g1 = (SF / PI + 4 * C1) * y * LOG2
    ZHy += _tail_sum(b0, b1, g0, g1, dl, S, JEXP)
    epsN = no["d2"] / 4 * nu ** 2 + no["inv"] + 3 * nu ** 2
    m = UP * (ZLy + ZHy) + (epsN * y + kK * y3) * sqn0 * nu
    first = ep["P2"].sqrt() * m + ep["P1"].sqrt() * kK * y3 * sqn0 * nu
    second = rs(g * p) + rs(ep["P1"] * (y + kK * y3) * (no["n0"] * UP + nu ** 2))
    t["E_long"] = first * second / A1.sqrt() * rs(y) * y1 * rs(y1) * rs(y1 + kK)
    t["E_pp_m"] = RS_TH * (u * y1 / A1.sqrt() + kU / LOG2 * (-A((2, 3)) * a1).exp() * P("u53", u, 5, 3)) * g * (A((1, 5)) + 2 * SQ06 * eta * g ** 2 / (8 * PI))
    t["E_pp_n"] = 2 * RS_PSI * RS_TH * g * (SQ06 * eta * y + eta * nu3 / LOG2)
    cand = [no["d%d" % k] ** 2 * dl ** (2 * k - 1) / ((2 * PI) ** (2 * k) * (2 * k - 1)) for k in (1, 2, 3)]
    t["E_cmp"] = ep["R0"] * nw["int"] * 4 * (cand[0].min(cand[1]).min(cand[2]) + (no["d2"] / 4) ** 2 * nu ** 6)
    t["E_WW"] = ep["R0"] * nw["d2"] * (no["n0"] + nu ** 2) / (4 * A1 ** 2) * u ** 8
    t["F"] = t["main"] - sum(v_ for k_, v_ in t.items() if k_.startswith("E_"))
    return t


def point_pows(L):
    """exact powers at a point (for the identity check)"""
    l = L.log(); u = 1 / (L * l)
    out = {"u53": (A((5, 3)) * u.log()).exp()}
    for k, (n_, d_) in (("1/2", (1, 2)), ("3/4", (3, 4)), ("9/10", (9, 10))):
        out["u2s" + k] = (A((2 * n_, d_)) * u.log()).exp()
    return out


def tail(Lstar, S):
    v = box(vars_at(Lstar))
    t = Phi(v, S)
    return t, v


# ---------------------------------------------------------------- cells
def cell_ranges():
    segs = [((41614, 1000), (43, 1), (1, 500)), ((43, 1), (60, 1), (1, 100)), ((60, 1), (200, 1), (1, 20)),
            ((200, 1), (1000, 1), (1, 5))]
    cells = []
    for lo, hi, w in segs:
        a = Q(*lo); b = Q(*hi); h = Q(*w)
        x = a
        while x < b:
            y = x + h
            if y > b:
                y = b
            cells.append((x, y))
            x = y
    return cells


def eval_cell(a, b, S):
    L = arb(a).union(arb(b))
    t = F_natural(L, S)
    return t


def run_cells(S, maxdepth=20):
    cells = cell_ranges()
    stack = [(a, b, 0) for a, b in cells]
    final = []
    fails = []
    nbis = 0
    rows = []
    while stack:
        a, b, d = stack.pop()
        t = eval_cell(a, b, S)
        Flo = t["F"].lower()
        if Flo > 0:
            rows.append((a, b, d, float(Flo), float(t["main"].upper()), float(t["main"].lower())))
        elif d < maxdepth:
            m = (a + b) / 2
            stack.append((m, b, d + 1)); stack.append((a, m, d + 1)); nbis += 1
        else:
            fails.append((float(a), float(b), float(Flo)))
            rows.append((a, b, d, float(Flo), float(t["main"].upper()), float(t["main"].lower())))
    rows.sort(key=lambda r: r[0])
    return cells, rows, fails, nbis


def fl(x):
    return [float(x.lower()), float(x.upper())]


def main():
    smoke = "--smoke" in sys.argv
    log = open(os.path.join(RES, "goldbach_fpos_arb_smoke.txt" if smoke else "goldbach_fpos_arb.txt"), "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True); log.write(msg + "\n"); log.flush()
    out = {"prec": PREC, "smoke": smoke}
    t0 = time.time()
    S = constants()
    tc = time.time() - t0
    nw, no, nP, ia, ep = S["nw"], S["no"], S["nP"], S["ia"], S["ep"]
    cons = {}
    for nm_, d in (("w", nw), ("omega", no), ("omega2", nP)):
        for k, v in d.items():
            cons["%s.%s" % (nm_, k)] = [str(v), float(v.upper())]
    for k, v in ia.items():
        cons["a." + k] = [str(v), float(v.upper())]
    cons["C2ibp"] = [str(S["C2ibp"]), float(S["C2ibp"].upper())]
    cons["B_zeta"] = [str(S["BZ"]), float(S["BZ"].upper())]
    for k, v in ep.items():
        if k != "P":
            cons["ep." + k] = [str(v), float(v.upper()) if k != "2C2" else float(v.lower())]
    cons["euler_P"] = ep["P"]
    cons["cpoly"] = str(S["cpoly"])
    # c'(delta) on [0, 1/5]: reported only (not used)
    out["constants"] = cons
    out["constants_seconds"] = tc
    say("constants (%.1f s)" % tc)
    for k, v in cons.items():
        say("  %-14s %s" % (k, v if not isinstance(v, list) else v[0]))
    # point values and identity check
    ref_pts = json.load(open(os.path.join(RES, "goldbach_fpos_interval.json")))["points"]
    pts = {}
    for key in ("41.6137", "42.8328", "50", "100", "1000"):
        # the first program's key "42.8328" is log(4e18) = 42.832826...
        Lp = arb(Q(*(fmpq_from_str(key)))) if key != "42.8328" else arb(4 * 10 ** 18).log()
        tn = F_natural(Lp, S, detail=True)
        # main recomputed with the Euler-product values printed in Appendix A (reported only): isolates the
        # effect of this program's own Euler-product bounds (P = 2e6) from the formula
        S_e2 = dict(S); ep2 = dict(S["ep"])
        ep2.update({"R1/2": A((50509362, 10 ** 7)),
                    "R3/4": A((10332042, 10 ** 6)), "R9/10": A((23019676, 10 ** 5))})
        S_e2["ep"] = ep2
        main_e2 = F_natural(Lp, S_e2)["main"]
        v = vars_at(Lp)
        tp = Phi(v, S, powv=point_pows(Lp))
        e2 = ref_pts.get(key, {})
        row = {}
        for k in ("main", "E_minor", "E_box", "E_long", "E_cmp", "E_WW", "E_pp_m", "E_pp_n", "F"):
            mine = tn[k]
            agree_id = mine.overlaps(tp[k])
            ref = e2.get(k)
            if ref is not None:
                lo, hi = ref
                mid = float(mine.mid())
                inside = (lo - 1e-9 * abs(lo) - 1e-300) <= mid <= (hi + 1e-9 * abs(hi) + 1e-300)
                rel = (mid - 0.5 * (lo + hi)) / (abs(0.5 * (lo + hi)) + 1e-300)
            else:
                inside, rel = None, None
            row[k] = {"arb": fl(mine), "phi_identity_overlap": bool(agree_id), "first_program": ref, "inside_or_1e-9": inside,
                      "rel_vs_first_program_mid": rel}
        row["F_over_main_lo"] = float(tn["F"].lower()) / float(tn["main"].upper())
        rm = e2.get("main")
        row["main_with_appendix_euler"] = {"arb": fl(main_e2),
                                           "rel_vs_first_program": (float(main_e2.mid()) - rm[0]) / rm[0] if rm else None}
        pts[key] = row
        say("L = %s: F = %s, F/main = %.5f %%; main with Appendix A Euler values %.12e (rel %s)"
            % (key, tn["F"], 100 * row["F_over_main_lo"], float(main_e2.mid()), row["main_with_appendix_euler"]["rel_vs_first_program"]))
        for k, r in row.items():
            if isinstance(r, dict) and "phi_identity_overlap" in r:
                say("   %-8s arb [%.10e, %.10e] id=%s first=%s inside=%s" % (k, r["arb"][0], r["arb"][1], r["phi_identity_overlap"], r["first_program"], r["inside_or_1e-9"]))
    out["points"] = pts
    # tails
    tails = {}
    for Ls in (Q(1000), Q(4283, 100)):
        tt, v = tail(arb(Ls), S)
        tails[str(Ls)] = {"terms": {k: fl(x) for k, x in tt.items()}, "F_lower": float(tt["F"].lower()),
                          "F_lower_over_main_hi": float(tt["F"].lower()) / float(tt["main"].upper()),
                          "pass": bool(tt["F"].lower() > 0),
                          "box_upper": {k: float(x.upper()) for k, x in v.items()}}
        say("tail L* = %s: F >= %.6e (%.3f %% of main); pass %s" % (Ls, float(tt["F"].lower()), 100 * tails[str(Ls)]["F_lower_over_main_hi"], tails[str(Ls)]["pass"]))
        for k, x in tt.items():
            say("   %-8s %s" % (k, x))
    out["tails"] = tails
    if not smoke:
        t1 = time.time()
        cells, rows, fails, nbis = run_cells(S)
        dt = time.time() - t1
        mins = min(rows, key=lambda r: r[3])
        minr = min(rows, key=lambda r: r[3] / r[4])
        out["cells"] = {"initial": len(cells), "final": len(rows), "bisections": nbis, "fails": fails,
                        "min_F_lo": mins[3], "min_F_lo_at": [str(mins[0]), str(mins[1])],
                        "min_rel": minr[3] / minr[4], "min_rel_at": [str(minr[0]), str(minr[1])], "seconds": dt,
                        "covered": [str(rows[0][0]), str(rows[-1][1])]}
        # coverage check with exact rational endpoints: consecutive, from 41614/1000 to 1000
        gaps = [(str(r0[1]), str(r1[0])) for r0, r1 in zip(rows[:-1], rows[1:]) if r0[1] != r1[0]]
        out["cells"]["gaps"] = gaps[:10]
        # min over [42.83, 1000]
        prim = [r for r in rows if r[0] >= Q(4283, 100)]
        mp_ = min(prim, key=lambda r: r[3] / r[4])
        out["cells"]["min_rel_from_42.83"] = mp_[3] / mp_[4]
        out["cells"]["min_rel_from_42.83_at"] = [str(mp_[0]), str(mp_[1])]
        with open(os.path.join(RES, "goldbach_fpos_arb_cells.csv"), "w", encoding="utf-8", newline="") as f:
            f.write("L_lo,L_hi,depth,F_lower,main_upper,main_lower\n")
            for r in rows:
                f.write("%s,%s,%d,%.9e,%.9e,%.9e\n" % (r[0], r[1], r[2], r[3], r[4], r[5]))
        say("cells: %d initial, %d final, %d bisections, fails %d, min F_lo %.4e at %s, min F_lo/main_hi %.4f %% at %s, %.0f s"
              % (len(cells), len(rows), nbis, len(fails), mins[3], (str(mins[0]), str(mins[1])), 100 * minr[3] / minr[4], (str(minr[0]), str(minr[1])), dt))
        say("   min F_lo/main_hi on [42.83, 1000]: %.4f %% at %s; gaps %s" % (100 * out["cells"]["min_rel_from_42.83"], out["cells"]["min_rel_from_42.83_at"], gaps[:3]))
        out["PASS"] = (len(fails) == 0 and not gaps and all(v["pass"] for v in tails.values())
                       and rows[0][0] == Q(41614, 1000) and rows[-1][1] == Q(1000))
        say("PASS:", out["PASS"])
    out["seconds"] = time.time() - t0
    name = "goldbach_fpos_arb_smoke.json" if smoke else "goldbach_fpos_arb.json"
    with open(os.path.join(RES, name), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)


def fmpq_from_str(s):
    if "." in s:
        a, b = s.split(".")
        return (int(a + b), 10 ** len(b))
    return (int(s), 1)


if __name__ == "__main__":
    main()

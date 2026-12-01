"""goldbach_fpos_interval.py - first verification of Proposition 7.6: F(L) > 0 for every L = log N >= 41.614,
in interval arithmetic (mpmath iv at 40 decimal digits; exact real-root isolation with sympy).

F(L) is the function of Appendix A, in units of U*N:
    F = main - E_cmp - E_WW - E_minor - E_box - E_long - E_pp_m - E_pp_n,
each term being the corresponding bound of Lemmas 7.1-7.5 divided by U*N, with the parameters of Section 7.1:
A0 = 3296.76, A1 = 10^7.5, K = A0 (L l)^2, U = A1 (L l)^4, Q0 = U/K, delta = U/N (l = log L), the weights
w = (1-x^4)^2, x = (8t-5)/3 on (1/4, 1) and omega = (1-y^2)^3, y = 10t-5 on (2/5, 3/5), c = 8, kappa0 = 0.8.
GRH enters the derivation of the inequality, not this script; the script only checks the inequality.

The specifications of Appendix A (each can only decrease F):
  (a) the free parameter T of Lemmas 2.3 and 6.1 is fixed: T = 4.16 for the minor arcs (q = Q0, lambda = 2 pi),
      T = 4.15 for the boxes (q = K, lambda = 2 pi; Lemma 7.2), T = 10 for B_zeta (profile omega^2, q = 1,
      lambda = 0; Lemma 7.1);
  (b) c(delta) is the exact polynomial autocorrelation of Section 7.1, evaluated at the upper end of delta on the
      cell; c is non-increasing on [0, 1/5], which is checked here exactly by Sturm counting;
  (c) the band sum of Z_H (Lemma 7.4) is taken over all j >= 0: j < 10 explicitly, j >= 10 by a closed-form
      geometric majorant;
  (d) Euler products are rigorous upper bounds (primes <= 10^6 in interval arithmetic, explicit tails);
      2 C_2 >= 1.32032 is checked.

Constants (Appendix A table). Every weight norm is an exact rational, or a rational combination of logarithms and
square roots of rationals, evaluated in interval arithmetic; L1 norms of derivatives via exact real-root isolation
of the next derivative and the antiderivative at the root enclosures.

Variables. F is evaluated as a function of nine variables of L (y = 1/L, nu = e^{-L/2}, y1 = 1/log L,
y2 = log log L/log L, y3 = log L/L, u = 1/(L log L), delta = U/N, xi = 1/log log K, eta = L^2 e^{-L/2}), each
positive and decreasing on [41, inf). On a cell [La, Lb] each variable is the hull of its endpoint values; on the
tail [L*, inf) each variable is [0, value at L*].

Cells. Compact range [42.83, 1000]: geometric cells of ratio 1.0005 in L; secondary range [41.614, 42.83]: the
same scheme. A cell whose lower bound is not > 0 is bisected, to depth 12 at most.

REGISTERED pass rule (fixed before the first run): PROVED on a range iff every final cell has interval lower bound
F > 0, with no exceptions, and the tail evaluation over [1000, inf) has lower bound > 0. The verdict lines are the
last line of the .txt output: "PASS primary (L >= 42.83): True; PASS secondary (L >= 41.614): True".
Reported, not part of the pass rule: the term enclosures at L = 41.6137, log(4e18), 50, 100, 1000 (the second
program compares its own values against these), and the tail evaluation started at L* = 42.83.

Usage: python -X utf8 goldbach_fpos_interval.py
Writes ../results/goldbach_fpos_interval.{txt,json}, goldbach_fpos_interval_constants.json,
goldbach_fpos_interval_cells_compact.csv, goldbach_fpos_interval_cells_secondary.csv.
Threads: single-threaded (mpmath, sympy, numpy sieve). Memory < 1 GB. Runtime about 2.5 minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "4")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from mpmath import iv, mp

iv.dps = 40
mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")


# ------------------------------------------------------------------ interval helpers
def I(x):
    """exact number -> interval (int, Fraction, sympy Rational, decimal string)."""
    if isinstance(x, str):
        x = Fr(x)
    if isinstance(x, sp.Rational):
        x = Fr(int(x.p), int(x.q))
    if isinstance(x, int):
        return iv.mpf(x)
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / x.denominator
    if isinstance(x, float):            # floats are exact binary numbers
        return iv.mpf(x)
    return iv.mpf(x)


def hull(*xs):
    lo = min((x.a for x in xs), key=lambda z: z)
    hi = max((x.b for x in xs), key=lambda z: z)
    return iv.mpf([lo, hi])


def imin(*xs):
    return iv.mpf([min(x.a for x in xs), min(x.b for x in xs)])


def imax0(x):
    z = iv.mpf(0)
    return iv.mpf([max(x.a, z.a), max(x.b, z.b)])


def pw(x, p):
    """x**p for an interval x >= 0 and exact p > 0 (monotone, endpoints evaluated outward)."""
    P = I(p)
    if x.a < 0:
        raise ValueError("pw of negative interval")
    lo = iv.mpf(0) if x.a == 0 else iv.exp(P * iv.log(iv.mpf(x.a)))
    hi = iv.exp(P * iv.log(iv.mpf(x.b))) if x.b > 0 else iv.mpf(0)
    return iv.mpf([lo.a, hi.b])


def s(x):
    return "[%s, %s]" % (mp.nstr(mp.mpf(x.a._mpi_[0]), 20), mp.nstr(mp.mpf(x.b._mpi_[1]), 20))


def f_(x):
    return float(mp.mpf(x.a._mpi_[0])), float(mp.mpf(x.b._mpi_[1]))


# ------------------------------------------------------------------ exact polynomial integrals
T = sp.Symbol("t")


def coeffs(P):
    return [(k, Fr(int(c.p), int(c.q))) for (k,), c in sp.Poly(sp.expand(P), T).terms()]


def logI(e):
    return iv.mpf(0) if e == 1 else iv.log(I(e))


def integ_log(P, m, a, b):
    """int_a^b P(t) log^m t dt, P polynomial (exact), m in {0,1,2}."""
    def at(e):
        R = [Fr(0), Fr(0), Fr(0)]
        for k, c in coeffs(P):
            n = k + 1
            en = Fr(e) ** n
            if m == 0:
                R[0] += c * en / n
            elif m == 1:
                R[1] += c * en / n; R[0] -= c * en / n ** 2
            else:
                R[2] += c * en / n; R[1] -= 2 * c * en / n ** 2; R[0] += 2 * c * en / n ** 3
        Le = logI(e)
        return I(R[0]) + I(R[1]) * Le + I(R[2]) * Le * Le
    return at(b) - at(a)


def integ_inv(P, a, b):
    """int_a^b P(t)/t dt."""
    cs = dict(coeffs(P))
    c0 = cs.pop(0, Fr(0))
    rest = sum(sp.Rational(c.numerator, c.denominator) * T ** (k - 1) for k, c in cs.items())
    return integ_log(rest, 0, a, b) + I(c0) * (logI(b) - logI(a))


def integ_rsqrt(P, a, b):
    """int_a^b P(t) t^{-1/2} dt."""
    def at(e):
        R = Fr(0)
        for k, c in coeffs(P):
            R += c * Fr(e) ** k / (k + Fr(1, 2))
        return I(R) * iv.sqrt(I(e))
    return at(b) - at(a)


def horner(P, x):
    """interval enclosure of the polynomial P (sympy expr in t) at interval x."""
    cs = sp.Poly(sp.expand(P), T).all_coeffs()
    r = iv.mpf(0)
    for c in cs:
        r = r * x + I(sp.Rational(c))
    return r


def roots_in(P, a, b, eps=sp.Rational(1, 10 ** 32)):
    """isolating rational intervals of the distinct real roots of P strictly inside (a, b)."""
    out = []
    for (lo, hi), _m in sp.Poly(sp.expand(P), T).intervals(eps=eps):
        lo, hi = Fr(int(lo.p), int(lo.q)), Fr(int(hi.p), int(hi.q))
        if hi < a or lo > b:
            continue
        if lo == hi and (lo == a or lo == b):
            continue                      # root at an endpoint: already a breakpoint
        if lo <= a <= hi or lo <= b <= hi:
            if (lo == a and hi == a) or (lo == b and hi == b):
                continue
            raise ValueError("root interval straddles an endpoint")
        out.append(iv.mpf([I(lo).a, I(hi).b]))
    return sorted(out, key=lambda x: x.a)


def abs_int_by_antider(Pzero, F_at, a, b):
    """int_a^b |f| where f = F' has the sign changes of the polynomial Pzero; F_at(interval) encloses F."""
    pts = [I(a)] + roots_in(Pzero, a, b) + [I(b)]
    vals = [F_at(p) for p in pts]
    tot = iv.mpf(0)
    for i in range(len(vals) - 1):
        d = vals[i + 1] - vals[i]
        tot += iv.mpf(max(abs(d.a), abs(d.b)))
    return iv.mpf([0, tot.b]), len(pts) - 2


def abs_int_poly(P, a, b):
    """upper bound for int_a^b |P(t)| dt (interval [0, ub])."""
    Q = sp.integrate(sp.expand(P), T)
    return abs_int_by_antider(P, lambda x: horner(Q, x), a, b)


# ------------------------------------------------------------------ weights and their norms
A_W, B_W = Fr(1, 4), Fr(1)
A_O, B_O = Fr(2, 5), Fr(3, 5)
XW = (8 * T - 5) / 3
W = sp.expand((1 - XW ** 4) ** 2)
YO = 10 * T - 5
OM = sp.expand((1 - YO ** 2) ** 3)


def profile_norms(v, a, b, dmax=0):
    dv = sp.diff(v, T)
    g = sp.expand(T * dv + v / 2)
    n = {}
    n["int"] = integ_log(v, 0, a, b)
    n["n0"] = integ_log(v * v, 0, a, b)
    n["n1"] = integ_log(g * g, 0, a, b)
    n["n2"] = integ_log(T ** 2 * v * v, 0, a, b)
    n["n3"] = integ_log(v * v, 2, a, b)
    n["n4"] = integ_log(v * v, 0, a, b) + 2 * integ_log(v * g, 1, a, b) + integ_log(g * g, 2, a, b)
    n["n5"] = integ_log(T ** 2 * v * v, 2, a, b)
    n["h1"] = integ_rsqrt(v, a, b)
    n["inv"] = integ_inv(v, a, b)
    for A in range(1, dmax + 1):
        n["d%d" % A], _ = abs_int_poly(sp.diff(v, T, A), a, b)
    return n


def autocorr_poly():
    """c(d) = int omega(t) omega(t + d) dt, 0 <= d <= 1/5, exact polynomial in d; and the monotonicity check."""
    d = sp.Symbol("d")
    integrand = sp.expand(OM * OM.subs(T, T + d))
    c = sp.expand(sp.integrate(integrand, (T, sp.Rational(2, 5), sp.Rational(3, 5) - d)))
    dc = sp.Poly(sp.diff(c, d), d)
    # strip the zeros of c' at d = 0 and d = 1/5, then count roots in [0, 1/5] exactly
    h = dc
    k0 = 0
    while h.eval(0) == 0:
        h = sp.Poly(sp.quo(h.as_expr(), d), d); k0 += 1
    k1 = 0
    while h.eval(sp.Rational(1, 5)) == 0:
        h = sp.Poly(sp.quo(h.as_expr(), d - sp.Rational(1, 5)), d); k1 += 1
    nroots = h.count_roots(0, sp.Rational(1, 5))
    sign_mid = sp.sign(dc.eval(sp.Rational(1, 10)))
    mono = {"zeros_stripped_at_0": k0, "zeros_stripped_at_1/5": k1, "roots_of_rest_in_[0,1/5]": int(nroots),
            "sign_c'(1/10)": int(sign_mid), "nonincreasing_on_[0,1/5]": bool(nroots == 0 and sign_mid < 0)}
    cs = [sp.Rational(x) for x in sp.Poly(c, d).all_coeffs()]
    return cs, mono, sp.Poly(c, d)


def c_eval(cs, x):
    r = iv.mpf(0)
    for c in cs:
        r = r * x + I(c)
    return r


def primes_upto(n):
    sv = np.ones(n + 1, dtype=bool); sv[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    return [int(p) for p in np.nonzero(sv)[0]]


def euler_products(P=10 ** 6):
    ps = primes_upto(P)
    one = iv.mpf(1)
    R = {"0": one, "1/2": one, "3/4": one, "9/10": one}
    P1 = one; P2 = one; C2 = one
    nine10 = I(Fr(9, 10))
    for p in ps:
        ip = iv.mpf(p); pm = iv.mpf(p - 1); pm2 = pm * pm
        sq = iv.sqrt(ip)
        R["0"] *= one + one / pm2
        R["1/2"] *= one + sq / pm2
        R["3/4"] *= one + sq * iv.sqrt(sq) / pm2
        R["9/10"] *= one + iv.exp(nine10 * iv.log(ip)) / pm2
        P1 *= one + one / (ip * pm)
        P2 *= one + (2 * ip - 1) / (ip * pm2)
        if p > 2:
            C2 *= one - one / pm2
    IP = iv.mpf(P)
    fac = ((IP + 1) / IP) ** 2
    for key, sig in (("0", Fr(0)), ("1/2", Fr(1, 2)), ("3/4", Fr(3, 4)), ("9/10", Fr(9, 10))):
        # sum_{n >= P+1} n^s/(n-1)^2 <= ((P+1)/P)^2 * P^{s-1}/(1-s); log(1+x) <= x
        tail = fac * iv.exp((I(sig) - 1) * iv.log(IP)) / (1 - I(sig))
        R[key] = iv.mpf(R[key].b) * iv.exp(tail)
    P1 = iv.mpf(P1.b) * iv.exp(one / IP)                    # sum_{n>P} 1/(n(n-1)) = 1/P
    P2 = iv.mpf(P2.b) * iv.exp(2 / (IP - 1))                # (2n-1)/(n(n-1)^2) <= 2/(n-1)^2
    # 2C_2 lower bound: log(1-x) >= -x/(1-x), x <= 1/P^2; sum_{n>P} 1/(n-1)^2 <= 1/(P-1)
    twoC2 = 2 * iv.mpf(C2.a) * iv.exp(-(one / (IP - 1)) * (one / (one - one / (IP * IP))))
    return {"R": R, "P1": P1, "P2": P2, "twoC2_lower": iv.mpf(twoC2.a), "nprimes": len(ps), "P": P}


# ------------------------------------------------------------------ frozen parameters
A0 = I("3296.76")
A1 = iv.mpf(10) ** 7 * iv.sqrt(iv.mpf(10))     # 10^7.5
a0 = iv.log(A0)
a1 = iv.log(A1)
C1, C2 = I("0.399"), I("5.338")
TWO_C2 = I("1.32032")
EG = iv.exp(iv.euler)
RS_PHI, RS_THETA, RS_PSI = I("2.50637"), I("1.01624"), I("1.03883")
UP, DN = I("1.000001"), I("0.999999")
CC = iv.mpf(8)                      # c of Lemma 7.4
KAP0 = I("0.8")
KAP1 = iv.mpf(5) / 3 - KAP0         # 1/0.6 - kappa0
PI = iv.pi
LOG2 = iv.log(iv.mpf(2))
LOG2PI = iv.log(2 * PI)
LOG2PIE = LOG2PI + 1
LOG06 = iv.log(I("0.6"))
A_FEJ = iv.log(I("1.5"))
S_FEJ = 2 * PI / A_FEJ
T_M = I("4.16")
T_B = I("4.15")
T_P = I("10")
JEXP = 10


def setup():
    t0 = time.time()
    K = {}
    K["nw"] = profile_norms(W, A_W, B_W, dmax=2)
    K["no"] = profile_norms(OM, A_O, B_O, dmax=3)
    K["no"]["d1sq"] = integ_log(sp.diff(OM, T) ** 2, 0, A_O, B_O)
    K["nP"] = profile_norms(sp.expand(OM * OM), A_O, B_O)
    # a(s) = omega(s) s^{-1/2}: a' = s^{-3/2} P1(s), a'' = s^{-5/2} P2(s)
    d1o, d2o = sp.diff(OM, T), sp.diff(OM, T, 2)
    Pa1 = sp.expand(T * d1o - OM / 2)
    Pa2 = sp.expand(T ** 2 * d2o - T * d1o + sp.Rational(3, 4) * OM)
    a_at = lambda x: horner(OM, x) / iv.sqrt(x)
    ap_at = lambda x: horner(Pa1, x) / (x * iv.sqrt(x))
    ia = {"a0": integ_rsqrt(OM, A_O, B_O)}
    ia["a1"], nr1 = abs_int_by_antider(Pa1, a_at, A_O, B_O)
    ia["a2"], nr2 = abs_int_by_antider(Pa2, ap_at, A_O, B_O)
    K["ia"] = ia
    K["ia_roots"] = (nr1, nr2)
    cs, mono, cpoly = autocorr_poly()
    K["c_coeffs"] = cs; K["c_mono"] = mono
    K["c0_check"] = c_eval(cs, iv.mpf(0)) - K["no"]["n0"]      # c(0) = int omega^2
    K["ep"] = euler_products()
    K["setup_s"] = time.time() - t0
    derived(K)
    return K


def fT(nm, Tv, lam):
    f1 = 2 * PI * (nm["n0"] + nm["n1"] / (Tv * Tv) + nm["n2"] * lam * lam / (Tv * Tv))
    f2 = 2 * PI * (nm["n3"] + nm["n4"] / (Tv * Tv) + nm["n5"] * lam * lam / (Tv * Tv))
    return f1, f2


def derived(K):
    nw, nP, ia = K["nw"], K["nP"], K["ia"]
    K["f_m"] = fT(nw, T_M, 2 * PI)
    K["f_b"] = fT(nw, T_B, 2 * PI)
    # Parseval constant B_zeta (Lemma 7.1): B of Lemma 2.3 with q = 1, lambda = 0, profile omega^2, T = T_P, times UP
    f1, f2 = fT(nP, T_P, iv.mpf(0))
    Lam = iv.log(T_P) - LOG2PI
    Eq = C1 * iv.log(T_P) + C2
    E1 = C2
    N1 = imax0(-LOG2PIE / PI + E1)
    head = 2 * nP["h1"] * (N1 + 2 * E1)
    cs = iv.sqrt(T_P) * (iv.sqrt(2 / PI ** 2 * (PI / 2 * Lam ** 2 + PI ** 3 / 8) * f1)
                         + iv.sqrt(2 * (PI / 2 * Eq ** 2 + C1 ** 2 * PI ** 3 / 8) * f2))
    K["B_P"] = UP * (head + cs)
    K["C2ibp"] = ia["a2"] / KAP1 ** 2 + I("18.75") * ia["a1"] / KAP1 ** 3 + ia["a0"] * (I("31.25") / KAP1 ** 3 + I("117.1875") / KAP1 ** 4)


# ------------------------------------------------------------------ the variables
VARS = ("y", "nu", "y1", "y2", "y3", "u", "delta", "xi", "eta")


def vars_at(L):
    Lv = iv.mpf(L)
    l = iv.log(Lv)
    lLl = iv.log(Lv * l)
    return {"y": 1 / Lv, "nu": iv.exp(-Lv / 2), "y1": 1 / l, "y2": iv.log(l) / l, "y3": l / Lv, "u": 1 / (Lv * l),
            "delta": iv.exp(a1 + 4 * lLl - Lv), "xi": 1 / iv.log(a0 + 2 * lLl), "eta": Lv * Lv * iv.exp(-Lv / 2)}


def vars_cell(La, Lb):
    va, vb = vars_at(La), vars_at(Lb)
    return {k: hull(va[k], vb[k]) for k in VARS}


def vars_tail(Ls):
    vs = vars_at(Ls)
    return {k: iv.mpf([0, vs[k].b]) for k in VARS}


# ------------------------------------------------------------------ the frozen inequality, units U*N
def M_dg(V, nw, aq, Tv, f12):
    """L * Delta_G(q, 2 pi, U; T) / U for log q = aq + 2 log(L l)  (Lemma 6.1; q = Q0: aq = a1 - a0; q = K: aq = a0)."""
    y1, y2, u = V["y1"], V["y2"], V["u"]
    kq = 2 + aq * y1 + 2 * y2                                       # log q / l
    E1y = C1 * kq + C2 * y1
    N1y = imax0((2 + (aq - LOG2PIE) * y1 + 2 * y2) / PI + E1y)
    head = 2 * nw["h1"] * (N1y + 2 * E1y)
    Lamy = 2 + (aq + iv.log(Tv) - LOG2PI) * y1 + 2 * y2
    Eqy = C1 * (2 + (aq + iv.log(Tv)) * y1 + 2 * y2) + C2 * y1
    f1, f2 = f12
    cs = iv.sqrt(Tv) * (iv.sqrt(2 / PI ** 2 * (PI / 2 * Lamy ** 2 + PI ** 3 / 8 * y1 ** 2) * f1)
                        + iv.sqrt(2 * (PI / 2 * Eqy ** 2 + C1 ** 2 * PI ** 3 / 8 * y1 ** 2) * f2))
    u2 = u * u
    t_log = 2 * kq * iv.exp(-a1) * u2 * u
    t_zero = UP / 2 * iv.exp((aq - a1) / 2) * (head + cs)
    t_triv = iv.exp((aq - a1) / 2) * iv.exp(-a1 / 2) * u2 * (nw["inv"] * y1 + 8 * iv.exp(-a1) * u2 * u2 * y1 + 2 * kq)
    return t_log + t_zero + t_triv


def wsum_y(V, kK, lTsy):
    """Wsum(log K, log T)*y given log(T + s)*y = lTsy (partial summation bound of the Fejer sum)."""
    y, y3 = V["y"], V["y3"]
    E1y = C1 * kK * y3 + C2 * y
    N1y = imax0((kK * y3 - LOG2PIE * y) / PI + E1y)
    return 2 * (N1y + E1y) + S_FEJ / PI * (kK * y3 + lTsy - LOG2PI * y) + 4 * (C1 * (kK * y3 + lTsy) + C2 * y)


def F_terms(V, K):
    nw, no, ep = K["nw"], K["no"], K["ep"]
    y, nu, y1, y2, y3, u, dl, xi, eta = (V[k] for k in VARS)
    kK = 2 + a0 * y1 + 2 * y2
    kU = 4 + a1 * y1 + 4 * y2
    t = {}
    # ---- main = S3K * Jw * Jo
    tails = [ep["R"]["1/2"] * iv.exp(-a0 / 2) * u,
             ep["R"]["3/4"] * iv.exp(-I(Fr(3, 4)) * a0) * u * iv.sqrt(u),
             ep["R"]["9/10"] * iv.exp(-I(Fr(9, 10)) * a0) * pw(u, Fr(9, 5))]
    S3K = TWO_C2 - imin(*tails)
    Jw = nw["int"] * DN - nw["d2"] / 12 * iv.exp(-2 * a1) * u ** 8
    cmin = c_eval(K["c_coeffs"], iv.mpf(dl.b))                  # c non-increasing: c(delta) >= c(delta_hi)
    Jo = cmin * DN - (no["d2"] + no["d1sq"]) / 6 * nu ** 4
    t["main"] = S3K * Jw * Jo
    R0 = ep["R"]["0"]
    om2 = no["n0"]
    # ---- Parseval mass / L
    p = om2 * UP + nu * K["B_P"] / 2 + nu * nu
    PoN_L = (1 + LOG06 * y) * p
    # ---- completion and W vs W~
    d1o, d2o, d3o = no["d1"], no["d2"], no["d3"]
    cmpA = imin(d1o ** 2 * dl / (2 * PI) ** 2, d2o ** 2 * dl ** 3 / (3 * (2 * PI) ** 4), d3o ** 2 * dl ** 5 / (5 * (2 * PI) ** 6))
    t["E_cmp"] = R0 * nw["int"] * 4 * (cmpA + (d2o / 4) ** 2 * nu ** 6)
    t["E_WW"] = R0 * nw["d2"] * (om2 + nu * nu) / 4 * iv.exp(-2 * a1) * u ** 8
    # ---- minor arcs: L*sup_minor = w0 r(K) L/K + L*DeltaG(Q0, 2pi)
    rKLK = iv.exp(-a0) * u * (EG * (y2 + y1 * iv.log(kK)) + RS_PHI * xi * y1)
    Mmin = nw["int"] * rKLK + M_dg(V, nw, a1 - a0, T_M, K["f_m"])
    t["E_minor"] = Mmin * PoN_L
    # ---- boxes: Delta_G at q = K, lambda = 2 pi, T = T_B (T = tau*lambda on the box at q)
    t["E_box"] = M_dg(V, nw, a0, T_B, K["f_b"]) * PoN_L
    # ---- long primes (Lemma 7.4), grouped so that every factor is bounded
    lT1y = iv.log(CC) * y + 1 - kU * y3                         # log T1 * y, T1 = cN/U
    NLy = CC / PI * (kK * y3 + lT1y - LOG2PIE * y) + (C1 * (kK * y3 + lT1y) + C2 * y) * dl
    W0y = wsum_y(V, kK, lT1y + y * iv.log(1 + S_FEJ * dl / CC))
    fej = PI ** 2 / 4 * A_FEJ
    ZLy = nw["int"] * iv.sqrt(fej * NLy * W0y)
    C2ibp = K["C2ibp"]
    sq_n0 = iv.sqrt(nw["n0"])
    ZHy = iv.mpf(0)
    for j in range(JEXP):
        tj = iv.mpf(2) ** j
        nBy = CC * tj / PI * (kK * y3 + lT1y - LOG2PIE * y + (j + 2) * LOG2 * y) \
            + 2 * (C1 * (kK * y3 + lT1y + (j + 1) * LOG2 * y) + C2 * y) * dl
        Wjy = wsum_y(V, kK, lT1y + (j + 1) * LOG2 * y + y * iv.log(1 + S_FEJ * dl / (CC * 2 * tj)))
        x = KAP0 * CC * tj
        WA = imin(nw["int"], nw["d1"] / x, nw["d2"] / (x * x))
        ZHy += WA * iv.sqrt(fej * nBy * Wjy) + sq_n0 * C2ibp * nBy * dl / (CC * CC * tj * tj)
    # j >= JEXP: nB_j*y <= 2^j (b0 + b1 j), W_j*y <= w0 + w1 j, WA_j <= d2/(kappa0 c 2^j)^2
    b0 = CC / PI * (kK * y3 + lT1y - LOG2PIE * y + 2 * LOG2 * y) + 2 * (C1 * (kK * y3 + lT1y + LOG2 * y) + C2 * y) * dl
    b1 = LOG2 * y * (CC / PI + 2 * C1 * dl)
    w0 = wsum_y(V, kK, lT1y + LOG2 * y + y * iv.log(1 + S_FEJ * dl / (2 * CC)))
    w1 = (S_FEJ / PI + 4 * C1) * LOG2 * y
    J = JEXP

    def gsum(r):        # sum_{j>=J} r^j, sum_{j>=J} j r^j
        rJ = r ** J
        return rJ / (1 - r), rJ * (J / (1 - r) + r / (1 - r) ** 2)
    g0, g1 = gsum(1 / (2 * iv.sqrt(iv.mpf(2))))                 # r = 2^{-3/2}
    above = nw["d2"] / (KAP0 * CC) ** 2 * iv.sqrt(fej) * ((b0 + w0) * g0 + (b1 + w1) * g1) / 2
    h0, h1_ = gsum(iv.mpf(1) / 2)
    below = sq_n0 * C2ibp * dl / CC ** 2 * (b0 * h0 + b1 * h1_)
    ZHy += above + below
    epsNy = (no["d2"] / 4 * nu * nu + no["inv"] + 3 * nu * nu) * y
    MKy = UP * (ZLy + ZHy) + (epsNy + kK * y3) * sq_n0 * nu
    sqYy_G = iv.sqrt(ep["P2"]) * MKy + iv.sqrt(ep["P1"]) * kK * y3 * sq_n0 * nu
    sqX2y = iv.sqrt(PoN_L) + iv.sqrt(ep["P1"] * (y + kK * y3) * (om2 * UP + nu * nu))
    t["E_long"] = sqYy_G * sqX2y * iv.exp(-a1 / 2) * iv.sqrt(y) * pw(y1, Fr(3, 2)) * iv.sqrt(y1 + kK)
    # ---- prime powers
    t["E_pp_m"] = RS_THETA * (iv.exp(-a1 / 2) * u * y1 + kU / LOG2 * iv.exp(-2 * a1 / 3) * pw(u, Fr(5, 3))) \
        * (1 + LOG06 * y) * (I("0.2") + 2 * iv.sqrt(I("0.6")) * eta * (1 + LOG06 * y) ** 2 / (8 * PI))
    t["E_pp_n"] = 2 * RS_PSI * RS_THETA * (1 + LOG06 * y) * (iv.sqrt(I("0.6")) * eta * y + eta * pw(nu, Fr(1, 3)) / LOG2)
    err = iv.mpf(0)
    for k in ("E_cmp", "E_WW", "E_minor", "E_box", "E_long", "E_pp_m", "E_pp_n"):
        err = err + t[k]
    t["err"] = err
    t["F"] = t["main"] - err
    return t


def F_lower(V, K):
    t = F_terms(V, K)
    return t["F"].a, t


# ------------------------------------------------------------------ cell runs
def cover(La, Lb, K, ratio, depth=12, csv=None):
    """geometric cells of the given ratio on [La, Lb], bisected on failure; returns stats and failing cells."""
    mp.dps = 40
    La, Lb = mp.mpf(La), mp.mpf(Lb)
    n = int(mp.ceil(mp.log(Lb / La) / mp.log(ratio)))
    edges = [La * mp.mpf(ratio) ** k for k in range(n)] + [Lb]
    stats = {"cells_initial": n, "cells_final": 0, "bisections": 0, "min_rel": None, "min_rel_at": None,
             "min_F": None, "min_F_at": None, "fails": []}
    stack = [(edges[i], edges[i + 1], 0) for i in range(n)][::-1]
    rows = []
    while stack:
        a, b, dpt = stack.pop()
        Flo, t = F_lower(vars_cell(a, b), K)
        rows.append("%s,%s,%d,%.6e,%.6e\n" % (mp.nstr(a, 17), mp.nstr(b, 17), dpt, float(Flo), float(t["main"].a)))
        if Flo > 0:
            stats["cells_final"] += 1
            rel = Flo / t["main"].a
            if stats["min_rel"] is None or rel < stats["min_rel"]:
                stats["min_rel"], stats["min_rel_at"] = rel, (a, b)
            if stats["min_F"] is None or Flo < stats["min_F"]:
                stats["min_F"], stats["min_F_at"] = Flo, (a, b)
        elif dpt < depth:
            stats["bisections"] += 1
            m = (a + b) / 2
            stack.append((m, b, dpt + 1)); stack.append((a, m, dpt + 1))
        else:
            stats["fails"].append((a, b, Flo))
    if csv:
        with open(os.path.join(RES, csv), "w", encoding="utf-8") as fh:
            fh.write("L_lo,L_hi,depth,F_lower,main_lower\n"); fh.writelines(rows)
    return stats


def fmt_stats(st):
    g = lambda x: float(mp.mpf(x._mpi_[0])) if hasattr(x, "_mpi_") else float(x)
    out = dict(st)
    out["min_rel"] = g(st["min_rel"]) if st["min_rel"] is not None else None
    out["min_F"] = g(st["min_F"]) if st["min_F"] is not None else None
    out["min_rel_at"] = [float(x) for x in st["min_rel_at"]] if st["min_rel_at"] else None
    out["min_F_at"] = [float(x) for x in st["min_F_at"]] if st["min_F_at"] else None
    out["fails"] = [[float(a), float(b), g(f)] for a, b, f in st["fails"]]
    return out


def terms_float(t):
    return {k: f_(v) for k, v in t.items()}


def constants_json(K):
    d = {"w_norms": {k: s(v) for k, v in K["nw"].items()}, "omega_norms": {k: s(v) for k, v in K["no"].items()},
         "omega2_norms": {k: s(v) for k, v in K["nP"].items()}, "ibp": {k: s(v) for k, v in K["ia"].items()},
         "ibp_interior_breakpoints": K["ia_roots"],
         "c_poly_coeffs_high_to_low": [str(c) for c in K["c_coeffs"]], "c_monotonicity": K["c_mono"],
         "c(0)-int omega^2": s(K["c0_check"]),
         "euler": {"R(" + k + ")": s(v) for k, v in K["ep"]["R"].items()},
         "P1": s(K["ep"]["P1"]), "P2": s(K["ep"]["P2"]), "2C2_lower": s(K["ep"]["twoC2_lower"]),
         "2C2_lower>=1.32032": bool(K["ep"]["twoC2_lower"].a >= TWO_C2.b), "primes_to": K["ep"]["P"],
         "B_P(T=10)": s(K["B_P"]), "C2ibp": s(K["C2ibp"]), "f_minor(T=4.16)": [s(x) for x in K["f_m"]],
         "f_box(T=4.15)": [s(x) for x in K["f_b"]], "A0": "3296.76", "A1": s(A1), "a0": s(a0), "a1": s(a1),
         "setup_seconds": K["setup_s"]}
    return d


def point_values(K):
    """Term enclosures of F at the five points L = 41.6137, log(4e18), 50, 100, 1000 (reported only; the second
    program compares its own point values against these)."""
    rows = {}
    for L in (41.6137, math.log(4e18), 50.0, 100.0, 1000.0):
        t = F_terms(vars_at(L), K)
        rows["%.6g" % L] = {k: f_(t[k]) for k in ("main", "E_minor", "E_box", "E_long", "E_cmp", "E_WW", "E_pp_m", "E_pp_n", "F")}
    return rows


def main():
    t0 = time.time()
    log = open(os.path.join(RES, "goldbach_fpos_interval.txt"), "w", encoding="utf-8")

    def say(*a):
        msg = " ".join(str(x) for x in a)
        print(msg, flush=True); log.write(msg + "\n"); log.flush()
    K = setup()
    C = constants_json(K)
    json.dump(C, open(os.path.join(RES, "goldbach_fpos_interval_constants.json"), "w"), indent=1)
    say("constants done %.1fs; c monotone: %s; 2C2 >= 1.32032: %s" % (time.time() - t0, K["c_mono"], C["2C2_lower>=1.32032"]))
    out = {"constants": "goldbach_fpos_interval_constants.json"}
    if not (K["c_mono"]["nonincreasing_on_[0,1/5]"] and C["2C2_lower>=1.32032"]):
        say("PRECONDITION FAILED"); out["precondition_failed"] = True
    out["points"] = point_values(K)
    for L, r in out["points"].items():
        say("point L=%s F [%.6g,%.6g] main %.6g minor %.6g box %.6g long %.4g"
            % (L, r["F"][0], r["F"][1], r["main"][0], r["E_minor"][1], r["E_box"][1], r["E_long"][1]))
    LSTAR = 1000
    # tail
    Ft, tt = F_lower(vars_tail(LSTAR), K)
    out["tail"] = {"Lstar": LSTAR, "F_lower": float(Ft), "terms": terms_float(tt), "pass": bool(Ft > 0)}
    say("tail [1000, inf): F >= %.6g  main >= %.6g  pass=%s" % (float(Ft), f_(tt["main"])[0], Ft > 0))
    Ft2, tt2 = F_lower(vars_tail(mp.mpf("42.83")), K)
    out["tail_from_42.83"] = {"F_lower": float(Ft2), "terms": terms_float(tt2), "pass": bool(Ft2 > 0)}
    say("tail [42.83, inf) (reported only): F >= %.6g pass=%s" % (float(Ft2), Ft2 > 0))
    # compact
    t1 = time.time()
    st = cover("42.83", LSTAR, K, "1.0005", csv="goldbach_fpos_interval_cells_compact.csv")
    out["compact"] = fmt_stats(st)
    out["compact"]["seconds"] = time.time() - t1
    say("compact [42.83, 1000]:", json.dumps(out["compact"]))
    # secondary
    t1 = time.time()
    st2 = cover("41.614", "42.83", K, "1.0005", csv="goldbach_fpos_interval_cells_secondary.csv")
    out["secondary"] = fmt_stats(st2)
    out["secondary"]["seconds"] = time.time() - t1
    if st2["fails"]:
        out["secondary"]["proof_holds_from"] = float(max(b for a, b, f in st2["fails"]))
    say("secondary [41.614, 42.83]:", json.dumps(out["secondary"]))
    out["PASS_primary"] = bool(out["tail"]["pass"] and not st["fails"] and not out.get("precondition_failed"))
    out["PASS_secondary"] = bool(out["PASS_primary"] and not st2["fails"])
    out["seconds"] = time.time() - t0
    say("PASS primary (L >= 42.83): %s; PASS secondary (L >= 41.614): %s; %.0fs" % (out["PASS_primary"], out["PASS_secondary"], out["seconds"]))
    json.dump(out, open(os.path.join(RES, "goldbach_fpos_interval.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()

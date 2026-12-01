"""goldbach_fpos_float.py - third, floating-point evaluation of the function F(L) of Proposition 7.6 and Appendix A
(the evaluation at 406 points that Appendix A mentions). It is a consistency check, not a proof.

F is evaluated in natural units (N, U, K as numbers, mpmath, no normalised variables) from the bounds of
Lemmas 7.1-7.5 with the specifications of Appendix A, with weight norms computed here by mpmath quadrature (not by
the exact-rational route of the first program) and Euler products by a separate floating-point sieve. The first
program, goldbach_fpos_interval.py, is imported only to be compared against, and its constants file
../results/goldbach_fpos_interval_constants.json is read for the same purpose; run that program first.

REGISTERED checks (fixed before the first run):
  V1  Constants. The weight norms (int w, n0..n5, h1, int w/t, ||w'||_1, ||w''||_1, int om^2, int om/t, ||om'||_2^2,
      ||om^(A)||_1 A<=3, the om^2 profile norms, int|a|, int|a'|, int|a''|), the Euler products R(0), R(1/2), R(3/4),
      R(9/10), P1, P2, and the bound 2C2 >= 1.32032 agree with the first program's constants to relative 1e-8
      (upper ends for the L1 norms; the products to 1e-6, since the first program adds a cruder tail).
  V2  Term agreement. At L in {41.614, 41.6137, log(4e18), 45, 50, 100, 1000, 1e4, 1e6}, every term (main, E_cmp, E_WW,
      E_minor, E_box, E_long, E_pp_m, E_pp_n) of this evaluation agrees with the midpoint of the first program's
      enclosure F_terms(vars_at(L)) to relative 1e-4, except E_long, E_cmp and E_WW, where the first program's
      interval has lower end 0 by construction: there this evaluation must lie inside that interval and agree with
      its upper end to relative 1e-4.
  V3  Sign. This evaluation's F is > 0 at 400 log-spaced points of [41.614, 1e3] and at L = 1e4, 1e6, 1e10, 1e20,
      1e50, 1e100 (406 points; no overflow, as mpmath exponents are unbounded); predicted min F/main >= 0.5 % (at
      L = 41.614).
  V4  Alternative forms. Replacing 1/N by 1/N^2 in the bound for P/N (Lemma 7.1), and N^{1/3}, L/log 2 by
      (0.6N)^{1/3}, log_2(0.6N) in E_pp_n (Lemma 7.5 and Appendix A), changes F by < 1e-15 at every point of V2.
      Outcome: refuted. The change is up to 7.8e-10 (at L = 41.614, where F = 2.5e-4), so the output reports
      "V4 pass=False". It does not affect Proposition 7.6: in both places F uses the form with the larger error
      term (1/N >= 1/N^2, and N^{1/3} L/log 2 >= (0.6N)^{1/3} log_2(0.6N)), as Lemma 7.1 and Appendix A state.
  V5  Monotonicity of c. c(delta) = int om(t) om(t+delta) dt is recomputed symbolically (sympy) and c'(delta) is
      checked to have no root in (0, 1/5) by an independent route (sympy real_roots).
The verdict lines are the last lines of the .txt output: "V2 pass=True  V4 pass=False" and the V3 line with
'pass': True; V1 and V5 are the first lines.

Usage: python -X utf8 goldbach_fpos_float.py      (after goldbach_fpos_interval.py)
Writes ../results/goldbach_fpos_float.{txt,json}.
Threads: single (mpmath, sympy, numpy sieve). Memory < 1 GB. Runtime about 2.5 minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "4")
import json, math, sys, time
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")

C1, C2 = mp.mpf("0.399"), mp.mpf("5.338")
TWOC2 = mp.mpf("1.32032")
A0 = mp.mpf("3296.76")
A1 = mp.mpf(10) ** mp.mpf("7.5")
UP, DN = mp.mpf("1.000001"), mp.mpf("0.999999")
CC, KAP0 = mp.mpf(8), mp.mpf("0.8")
KAP1 = 1 / mp.mpf("0.6") - KAP0
AF = mp.log(mp.mpf("1.5"))
SF = 2 * mp.pi / AF
TM, TB, TP = mp.mpf("4.16"), mp.mpf("4.15"), mp.mpf(10)


# ------------------------------------------------------------------ weights (natural definitions)
def w(t):
    x = (t - mp.mpf(5) / 8) / (mp.mpf(3) / 8)
    return (1 - x ** 4) ** 2 if abs(x) < 1 else mp.mpf(0)


def om(t):
    y = (t - mp.mpf(1) / 2) / mp.mpf("0.1")
    return (1 - y ** 2) ** 3 if abs(y) < 1 else mp.mpf(0)


def Q(f, a, b, n=16):
    return mp.quad(f, mp.linspace(a, b, n + 1))


def absQ(f, a, b, n=400):
    # L1 norm of a piecewise-polynomial derivative: many subintervals, so sign changes are resolved by quadrature
    return mp.quad(lambda t: abs(f(t)), mp.linspace(a, b, n + 1))


def prof(v, a, b):
    dv = lambda t: mp.diff(v, t)
    g = lambda t: t * dv(t) + v(t) / 2
    n = {}
    n["int"] = Q(v, a, b)
    n["n0"] = Q(lambda t: v(t) ** 2, a, b)
    n["n1"] = Q(lambda t: g(t) ** 2, a, b)
    n["n2"] = Q(lambda t: t ** 2 * v(t) ** 2, a, b)
    n["n3"] = Q(lambda t: mp.log(t) ** 2 * v(t) ** 2, a, b)
    n["n4"] = Q(lambda t: (v(t) + mp.log(t) * g(t)) ** 2, a, b)
    n["n5"] = Q(lambda t: mp.log(t) ** 2 * t ** 2 * v(t) ** 2, a, b)
    n["h1"] = Q(lambda t: v(t) / mp.sqrt(t), a, b)
    n["inv"] = Q(lambda t: v(t) / t, a, b)
    return n


def setup():
    mp.mp.dps = 30
    K = {}
    a, b = mp.mpf(1) / 4, mp.mpf(1)
    K["nw"] = prof(w, a, b)
    K["nw"]["d1"] = absQ(lambda t: mp.diff(w, t), a, b)
    K["nw"]["d2"] = absQ(lambda t: mp.diff(w, t, 2), a, b)
    oa, ob = mp.mpf("0.4"), mp.mpf("0.6")
    K["no"] = prof(om, oa, ob)
    for A in (1, 2, 3):
        K["no"]["d%d" % A] = absQ(lambda t: mp.diff(om, t, A), oa, ob)
    K["no"]["d1sq"] = Q(lambda t: mp.diff(om, t) ** 2, oa, ob)
    K["nP"] = prof(lambda t: om(t) ** 2, oa, ob)
    av = lambda s: om(s) / mp.sqrt(s)
    K["ia"] = {"a0": Q(av, oa, ob), "a1": absQ(lambda s: mp.diff(av, s), oa, ob),
               "a2": absQ(lambda s: mp.diff(av, s, 2), oa, ob)}
    ia = K["ia"]
    K["C2ibp"] = ia["a2"] / KAP1 ** 2 + mp.mpf("18.75") * ia["a1"] / KAP1 ** 3 + ia["a0"] * (mp.mpf("31.25") / KAP1 ** 3 + mp.mpf("117.1875") / KAP1 ** 4)
    # Euler products (float sieve, log-sum, tail sum_{n>P} n^s/(n-1)^2 <= ((P+1)/P)^2 P^{s-1}/(1-s))
    P = 10 ** 6
    sv = np.ones(P + 1, bool); sv[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    p = np.nonzero(sv)[0].astype(np.float64)
    ep = {}
    for key, s in (("0", 0.0), ("1/2", 0.5), ("3/4", 0.75), ("9/10", 0.9)):
        tail = ((P + 1) / P) ** 2 * P ** (s - 1) / (1 - s)
        ep[key] = mp.e ** (mp.mpf(float(np.sum(np.log1p(p ** s / (p - 1) ** 2)))) + tail)
    ep["P1"] = mp.e ** (mp.mpf(float(np.sum(np.log1p(1 / (p * (p - 1)))))) + mp.mpf(1) / P)
    ep["P2"] = mp.e ** (mp.mpf(float(np.sum(np.log1p((2 * p - 1) / (p * (p - 1) ** 2))))) + mp.mpf(2) / (P - 1))
    q = p[1:]
    ep["2C2"] = 2 * mp.e ** (mp.mpf(float(np.sum(np.log1p(-1 / (q - 1) ** 2)))) - mp.mpf(1) / (P - 1) * (1 + mp.mpf(1) / P ** 2))
    K["ep"] = ep
    mp.mp.dps = 50
    return K


def cdelta(d):
    d = mp.mpf(d)
    if d >= mp.mpf("0.2"):
        return mp.mpf(0)
    return mp.quad(lambda t: om(t) * om(t + d), mp.linspace(mp.mpf("0.4"), mp.mpf("0.6") - d, 9))


# ------------------------------------------------------------------ Lemma E1 / E2 in natural units
def Bq(nm, q, lam, T):
    E1 = C1 * mp.log(q) + C2
    N1 = max(mp.mpf(0), mp.log(q / (2 * mp.pi * mp.e)) / mp.pi + E1)
    Lam = mp.log(q * T / (2 * mp.pi))
    Im = 2 * T / mp.pi ** 2 * (mp.pi * Lam ** 2 / 2 + mp.pi ** 3 / 8)
    IE = 2 * T * (mp.pi * (C1 * mp.log(q * T) + C2) ** 2 / 2 + C1 ** 2 * mp.pi ** 3 / 8)
    f1 = 2 * mp.pi * (nm["n0"] + (nm["n1"] + lam ** 2 * nm["n2"]) / T ** 2)
    f2 = 2 * mp.pi * (nm["n3"] + (nm["n4"] + lam ** 2 * nm["n5"]) / T ** 2)
    return 2 * nm["h1"] * (N1 + 2 * E1), mp.sqrt(Im * f1) + mp.sqrt(IE * f2)


def DeltaG(nm, q, lam, T, U):
    head, cs = Bq(nm, q, lam, T)
    return 2 * mp.log(q) + mp.sqrt(q) * (UP * mp.sqrt(U) * (head + cs) / 2 + nm["inv"] + 8 / U + 2 * mp.log(q))


def Ncnt(q, T):
    return T / mp.pi * mp.log(q * T / (2 * mp.pi * mp.e)) + C1 * mp.log(q * T) + C2


def Wsum(q, T):
    E1 = C1 * mp.log(q) + C2
    N1 = max(mp.mpf(0), mp.log(q / (2 * mp.pi * mp.e)) / mp.pi + E1)
    return 2 * (N1 + E1) + SF / mp.pi * mp.log(q * (T + SF) / (2 * mp.pi)) + 4 * (C1 * mp.log(q * (T + SF)) + C2)


def F_nat(L, K, alt_pn=False, alt_ppn=False):
    nw, no, nP, ep = K["nw"], K["no"], K["nP"], K["ep"]
    L = mp.mpf(L)
    l = mp.log(L)
    N = mp.e ** L
    Kq = A0 * (L * l) ** 2
    U = A1 * (L * l) ** 4
    Q0 = U / Kq
    dl = U / N
    t = {}
    S3K = TWOC2 - min(ep["1/2"] * Kq ** mp.mpf("-0.5"), ep["3/4"] * Kq ** mp.mpf("-0.75"), ep["9/10"] * Kq ** mp.mpf("-0.9"))
    Jw = nw["int"] * DN - nw["d2"] / (12 * U ** 2)
    Jo = cdelta(dl) * DN - (no["d2"] + no["d1sq"]) / (6 * N ** 2)
    t["main"] = S3K * Jw * Jo
    R0 = ep["0"]
    om2 = no["n0"]
    hP, cP = Bq(nP, mp.mpf(1), mp.mpf(0), TP)
    BP = UP * (hP + cP)
    lg06N = L + mp.log(mp.mpf("0.6"))
    PoN = lg06N * (om2 * UP + BP / (2 * mp.sqrt(N)) + (1 / N ** 2 if alt_pn else 1 / N))
    t["E_cmp"] = R0 * nw["int"] * 4 * (min(no["d%d" % A] ** 2 * dl ** (2 * A - 1) / ((2 * mp.pi) ** (2 * A) * (2 * A - 1)) for A in (1, 2, 3))
                                      + (no["d2"] / 4) ** 2 / N ** 3)
    t["E_WW"] = R0 * nw["d2"] * (om2 + 1 / N) / (4 * U ** 2)
    llK = mp.log(mp.log(Kq))
    rK = mp.e ** mp.euler * llK + mp.mpf("2.50637") / llK
    t["E_minor"] = (nw["int"] * rK / Kq + DeltaG(nw, Q0, 2 * mp.pi, TM, U) / U) * PoN
    t["E_box"] = DeltaG(nw, Kq, 2 * mp.pi, TB, U) / U * PoN
    # LMS-E
    T1 = CC * N / U
    fej = mp.pi ** 2 / 4 * AF
    ZL = nw["int"] * U * mp.sqrt(fej * Ncnt(Kq, T1) * Wsum(Kq, T1))
    ZH = mp.mpf(0)
    sqn0U = mp.sqrt(U * nw["n0"])
    for j in range(0, 400):
        Tj = 2 ** j * T1
        nB = Tj / mp.pi * (mp.log(Kq * Tj / (2 * mp.pi * mp.e)) + 2 * mp.log(2)) + 2 * (C1 * mp.log(Kq * 2 * Tj) + C2)
        x = KAP0 * CC * 2 ** j
        WA = min(nw["int"], nw["d1"] / x, nw["d2"] / x ** 2)
        above = U * WA * mp.sqrt(fej * nB * Wsum(Kq, 2 * Tj))
        below = mp.sqrt(N) * K["C2ibp"] * nB / Tj ** 2 * sqn0U
        ZH += above + below
    # remainder j >= 400 is < 2^{-399} * ZH-scale; added as a crude geometric bound
    ZH *= 1 + mp.mpf(2) ** -300
    epsN = no["d2"] / (4 * N) + no["inv"] + 3 / N
    logK = mp.log(Kq)
    MK = UP * (ZL + ZH) + (epsN + logK) * sqn0U
    sqY = mp.sqrt(ep["P2"] * (1 + logK)) * MK + mp.sqrt(ep["P1"] * (1 + logK)) * logK * sqn0U
    P = N * PoN
    X2 = (mp.sqrt(P) + mp.sqrt(ep["P1"] * (1 + logK) * (N * om2 * UP + 1))) ** 2
    t["E_long"] = sqY * mp.sqrt(X2) / (U * N)
    # prime powers
    log2U = mp.log(U) / mp.log(2)
    maxr = lg06N * (mp.mpf("0.2") * N + 2 * mp.sqrt(mp.mpf("0.6") * N) * lg06N ** 2 / (8 * mp.pi))
    t["E_pp_m"] = mp.mpf("1.01624") * (mp.sqrt(U) + log2U * U ** (mp.mpf(1) / 3)) * maxr / (U * N)
    x06 = mp.mpf("0.6") * N
    if alt_ppn:
        pp = mp.sqrt(x06) + mp.log(x06) / mp.log(2) * x06 ** (mp.mpf(1) / 3)
    else:
        pp = mp.sqrt(x06) + L / mp.log(2) * N ** (mp.mpf(1) / 3)
    t["E_pp_n"] = 2 * mp.mpf("1.03883") * U * lg06N * mp.mpf("1.01624") * pp / (U * N)
    err = sum(t[k] for k in ("E_cmp", "E_WW", "E_minor", "E_box", "E_long", "E_pp_m", "E_pp_n"))
    t["F"] = t["main"] - err
    return t


def c_monotone():
    d, T = sp.symbols("d t")
    O = (1 - (10 * T - 5) ** 2) ** 3
    c = sp.expand(sp.integrate(sp.expand(O * O.subs(T, T + d)), (T, sp.Rational(2, 5), sp.Rational(3, 5) - d)))
    dc = sp.factor(sp.diff(c, d))
    roots = [r for r in sp.Poly(sp.diff(c, d), d).real_roots() if 0 < r < sp.Rational(1, 5)]
    return str(c), str(dc), [str(r) for r in roots], float(sp.diff(c, d).subs(d, sp.Rational(1, 10)))


def main():
    t0 = time.time()
    out = {}
    K = setup()
    out["setup_s"] = time.time() - t0
    # V1: constants against the first program
    E2c = json.load(open(os.path.join(RES, "goldbach_fpos_interval_constants.json"), encoding="utf-8"))

    def hi(sv):
        return mp.mpf(sv.strip("[]").split(",")[1])
    cmp = {}
    for grp, mine in (("w_norms", K["nw"]), ("omega_norms", K["no"]), ("omega2_norms", K["nP"]), ("ibp", K["ia"])):
        for k, v in mine.items():
            if k in E2c[grp]:
                ref = hi(E2c[grp][k])
                cmp[grp + "." + k] = [float(v), float(ref), float(abs(v - ref) / abs(ref))]
    for k in ("0", "1/2", "3/4", "9/10"):
        ref = hi(E2c["euler"]["R(" + k + ")"])
        cmp["R(" + k + ")"] = [float(K["ep"][k]), float(ref), float(abs(K["ep"][k] - ref) / ref)]
    for k in ("P1", "P2"):
        ref = hi(E2c[k]); cmp[k] = [float(K["ep"][k]), float(ref), float(abs(K["ep"][k] - ref) / ref)]
    ref = hi(E2c["C2ibp"]); cmp["C2ibp"] = [float(K["C2ibp"]), float(ref), float(abs(K["C2ibp"] - ref) / ref)]
    cmp["2C2_mine"] = float(K["ep"]["2C2"])
    out["V1_constants"] = cmp
    tol = {k: (1e-6 if k.startswith(("R(", "P1", "P2")) else 1e-8) for k in cmp if isinstance(cmp[k], list)}
    out["V1_pass"] = bool(all(cmp[k][2] <= tol[k] for k in tol) and K["ep"]["2C2"] >= TWOC2)
    cs = [cdelta(x) for x in ("0.01", "0.0155", "0.05")]
    print("V1", out["V1_pass"], "%.0fs" % (time.time() - t0), flush=True)
    # V5
    c, dc, roots, sgn = c_monotone()
    out["V5"] = {"c_poly": c, "c_prime_factored": dc, "roots_in_(0,1/5)": roots, "c'(1/10)": sgn,
                 "pass": (len(roots) == 0 and sgn < 0)}
    d = sp.Symbol("d")
    cpoly = sp.sympify(c)
    out["V5"]["c_at_quad_vs_poly"] = [[x, float(v), float(cpoly.subs(d, sp.Rational(x)))] for x, v in zip(("0.01", "0.0155", "0.05"), cs)]
    print("V5", out["V5"]["pass"], roots, flush=True)
    # V2: term agreement with the first program
    sys.path.insert(0, HERE)
    import goldbach_fpos_interval as E2
    KK = E2.setup()
    pts = [41.614, 41.6137, math.log(4e18), 45.0, 50.0, 100.0, 1000.0, 1e4, 1e6]
    rows = {}
    ok2 = True
    ok4 = True
    for Lv in pts:
        mine = F_nat(Lv, K)
        mine1 = F_nat(Lv, K, alt_pn=True, alt_ppn=True)
        tt = E2.F_terms(E2.vars_at(mp.mpf(Lv)), KK)
        r = {}
        for k in ("main", "E_cmp", "E_WW", "E_minor", "E_box", "E_long", "E_pp_m", "E_pp_n", "F"):
            lo, hi_ = E2.f_(tt[k])
            mv = float(mine[k])
            if k in ("E_long", "E_cmp", "E_WW"):
                rel = abs(mv - hi_) / abs(hi_) if hi_ != 0 else 0.0
                good = (lo - 1e-12 * abs(hi_) <= mv <= hi_ * (1 + 1e-4)) and rel <= 1e-4
            elif k == "F":
                rel = None
                good = lo - 1e-6 * abs(hi_) <= mv
            else:
                mid = 0.5 * (lo + hi_)
                rel = abs(mv - mid) / abs(mid) if mid != 0 else abs(mv)
                good = rel <= 1e-4
            ok2 &= bool(good)
            r[k] = {"float": mv, "interval": [lo, hi_], "rel": rel, "ok": bool(good)}
        r["V4_change"] = float(abs(mine1["F"] - mine["F"]))
        ok4 &= bool(r["V4_change"] < 1e-15)
        r["F/main"] = float(mine["F"] / mine["main"])
        rows["%.6g" % Lv] = r
        print("L=%.6g F=%.6e F/main=%.4f%% interval F=[%.6e, %.6e] ok=%s" % (Lv, float(mine["F"]), 100 * r["F/main"], r["F"]["interval"][0],
                                                                      r["F"]["interval"][1], all(v["ok"] for v in r.values() if isinstance(v, dict))), flush=True)
    out["V2"] = rows
    out["V2_pass"] = ok2
    out["V4_pass"] = ok4
    # V3: sign scan
    grid = [mp.e ** x for x in mp.linspace(mp.log(41.614), mp.log(1000), 400)] + [mp.mpf(x) for x in ("1e4", "1e6", "1e10", "1e20", "1e50", "1e100")]
    worst = None
    bad = []
    for Lv in grid:
        tq = F_nat(Lv, K)
        rel = tq["F"] / tq["main"]
        if tq["F"] <= 0:
            bad.append(float(Lv))
        if worst is None or rel < worst[1]:
            worst = (float(Lv), float(rel))
    big = {"%g" % float(x): float(F_nat(x, K)["F"] / F_nat(x, K)["main"]) for x in (mp.mpf("1e10"), mp.mpf("1e50"), mp.mpf("1e100"))}
    out["V3"] = {"points": len(grid), "bad": bad, "min_F/main": worst, "F/main_large": big, "pass": (not bad and worst[1] >= 0.005)}
    print("V3", out["V3"], flush=True)
    out["seconds"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, "goldbach_fpos_float.json"), "w", encoding="utf-8"), indent=1, default=str)
    with open(os.path.join(RES, "goldbach_fpos_float.txt"), "w", encoding="utf-8") as fh:
        fh.write("V1 constants pass=%s\n" % out["V1_pass"])
        for k, v in cmp.items():
            fh.write("  %s %s\n" % (k, v))
        fh.write("V5 c monotone pass=%s roots=%s c'(1/10)=%s\n" % (out["V5"]["pass"], roots, sgn))
        for L_, r in rows.items():
            fh.write("V2 L=%s F/main=%.5f%% V4 change=%.3e\n" % (L_, 100 * r["F/main"], r["V4_change"]))
            for k, v in r.items():
                if isinstance(v, dict):
                    fh.write("    %-7s float %.10e  interval [%.10e, %.10e] rel %s ok %s\n" % (k, v["float"], v["interval"][0], v["interval"][1], v["rel"], v["ok"]))
        fh.write("V2 pass=%s  V4 pass=%s\nV3 %s\nseconds %.0f\n" % (out["V2_pass"], out["V4_pass"], out["V3"], out["seconds"]))
    print("done %.0fs" % out["seconds"])


if __name__ == "__main__":
    main()

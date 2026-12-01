"""Certified enclosures of the sieve quantity Phi_B(theta, zeta, beta; c) at two parameter points.

    Phi_B(theta, zeta, beta; c) = (e^-gamma / zeta) [ f(theta/zeta) - 1/2 int_zeta^beta F((theta - t)/zeta) dt/t ]
                                  - c ( 1/2 mu3b + 1/2 mu4b + mu30 ),

    mu3b = int_zeta^{min(beta, 1-2beta)} log((1-a-beta)/beta) da / (a(1-a)),
    mu30 = int_beta^{1/3} log((1-2a)/a) da / (a(1-a)),
    mu4b = int_zeta^{min(beta, 1-3beta)} (1/a) int_beta^{(1-a)/3} log((1-a-2b)/b) db / (b(1-a-b)) da,

where F, f are the functions of the linear sieve:
    F(s) = 2e^gamma/s (0 < s <= 3),  f(s) = 2e^gamma log(s-1)/s (2 <= s <= 4),
    (sF(s))' = f(s-1) (s > 3),       (sf(s))' = F(s-1) (s > 2).

Point (b): zeta = 0.0908, beta = 0.2837, theta = 0.4635902, c = 4     (threshold k >= 3.7285).
Point (c): zeta = 0.0902, beta = 0.2791, theta = 1 - 2/3.7032 - 10^-6, c = 3.9171 (threshold k >= 3.7032).

Method.
  1. Only F on [1.98, 4.11] and f at s in [5.09, 5.11] are needed. There the delay equations integrate in
     closed form up to one quadrature:
        g(x) = int_2^x log(v-1)/v dv = (log x)^2/2 + Li2(1/x) - pi^2/12          (2 <= x),
        F(s) = 2e^gamma (1 + g(s-1)) / s                                          (3 <= s <= 5),
        f(s) = 2e^gamma [ log(s-1) + int_2^{s-2} g(x)/(x+1) dx ] / s               (4 <= s <= 6).
     The prefactor e^-gamma cancels 2e^gamma exactly.
  2. The inner integral of mu4b is evaluated in closed form with Li2 (antiderivative P below; its
     derivative is the integrand, checked symbolically in the comments and numerically by an
     independent floating-point quadrature of the original double integral).
  3. Every remaining one-dimensional integral is computed with ball arithmetic (Arb, 128 bits) by the
     rigorous Gauss-Legendre integrator of Arb (Petras' algorithm with error bounds from the maximum of
     the analytic integrand on Bernstein ellipses). The integrands use log and Li2 only on regions where
     they are analytic: every evaluation on a complex ball first checks Re(arg) > 0 for log and
     Re(arg) < 1 for Li2 and otherwise returns a non-finite ball, as the integrator requires.
  4. All parameters are exact rationals; the side conditions are checked exactly.

REGISTERED pass clauses (fixed before the first run):
  P1  the certified enclosure of Phi_B at point (b) has lower endpoint > 0.
  P2  the certified enclosure of Phi_B at point (c) has lower endpoint > 0.
  P3  (consistency, not part of the proof) an independent floating-point evaluation from the original
      definitions (nested adaptive quadrature, 30 digits) lies inside each certified enclosure to within
      1e-12, for every component.
  Side conditions checked exactly at both points: zeta < beta <= 1/3, beta > max(1/4, (1-zeta)/4),
  beta*k > 1, beta < theta < 1 - 2/k, 4 <= theta/zeta <= 6, (theta-zeta)/zeta <= 5, zeta <= theta - 3 zeta <= beta,
  zeta < 1 - 3 beta.

Usage: python -X utf8 goldbach_threshold_certificate.py OUT_PREFIX    (writes OUT_PREFIX.txt and OUT_PREFIX.json)
Deterministic, single thread.
"""
import json
import sys

import mpmath
from flint import acb, arb, ctx, fmpq

ctx.prec = 128
ctx.threads = 1
TOL = arb(2) ** -100

NAN = acb(arb.nan())


def q(s):
    """Exact rational from a decimal string."""
    if "." in s:
        i, d = s.split(".")
        return fmpq(int(i + d), 10 ** len(d))
    return fmpq(int(s))


def A(x):
    return acb(arb(x)) if isinstance(x, fmpq) else acb(x)


def LOG(z, an):
    if an and not (z.real > 0):
        return NAN
    return z.log(analytic=an)


def LI2(z, an):
    if an and not (z.real < 1):
        return NAN
    return z.polylog(2)


def integral(fn, a, b):
    r = acb.integral(fn, A(a), A(b), rel_tol=TOL, abs_tol=TOL, eval_limit=10 ** 7)
    assert r.real.is_finite() and r.imag.contains(0), "integration failed"
    return r.real


PI2_12 = arb.pi() ** 2 / 12


def g(x, an):
    # int_2^x log(v-1)/v dv; derivative log x/x + log(1-1/x)/x = log(x-1)/x, and g(2) = 0.
    lx = LOG(x, an)
    return lx * lx / 2 + LI2(1 / x, an) - PI2_12


def phi(s, an):
    # F(s) / (2 e^gamma) for 3 <= s <= 5
    return (1 + g(s - 1, an)) / s


def mu4_inner_P(b, c, an):
    # Antiderivative in b of (log(c-2b) - log b)(1/b + 1/(c-b)), valid for 0 < b <= c/3:
    #   int log(c-2b)/b    = log c log b - Li2(2b/c)
    #   int log(c-2b)/(c-b) = -[ (log 2(c-b))^2/2 + Li2(c/(2(c-b))) ]
    #   int log b / b       = (log b)^2/2
    #   int log b/(c-b)     = -log c log(c-b) + Li2(1-b/c)
    lc, lb, lcb = LOG(c, an), LOG(b, an), LOG(c - b, an)
    l2cb = LOG(2 * (c - b), an)
    A1 = lc * lb - LI2(2 * b / c, an)
    A2 = -(l2cb * l2cb / 2 + LI2(c / (2 * (c - b)), an))
    A3 = lb * lb / 2
    A4 = -lc * lcb + LI2(1 - b / c, an)
    return A1 + A2 - A3 - A4


def components(zeta_q, beta_q, theta_q):
    zeta, beta, theta = A(zeta_q), A(beta_q), A(theta_q)
    s0 = theta / zeta
    # (e^-gamma/zeta) f(theta/zeta) = (2/theta) [log(s0-1) + int_2^{s0-2} g(x)/(x+1) dx]
    H = integral(lambda x, an: g(x, an) / (x + 1), fmpq(2), theta_q / zeta_q - 2)
    Tf = (2 / theta.real) * ((s0 - 1).log().real + H)
    # (e^-gamma/zeta) (1/2) int_zeta^beta F((theta-t)/zeta) dt/t = (1/zeta) int_zeta^beta phi((theta-t)/zeta) dt/t,
    # split at t* = theta - 3 zeta, where (theta - t)/zeta = 3.
    tstar_q = theta_q - 3 * zeta_q
    J1 = integral(lambda t, an: phi((theta - t) / zeta, an) / t, zeta_q, tstar_q)
    tstar = A(tstar_q)
    # for t in [t*, beta], phi = zeta/(theta - t): closed form (zeta/theta)[log(t/(theta-t))]
    J2 = (zeta / theta) * ((beta / (theta - beta)).log() - (tstar / (theta - tstar)).log())
    TF = (J1 + J2.real) / zeta.real
    up3 = min(beta_q, 1 - 2 * beta_q)
    mu3b = integral(lambda a, an: LOG((1 - a - beta) / beta, an) / (a * (1 - a)), zeta_q, up3)
    mu30 = integral(lambda a, an: LOG((1 - 2 * a) / a, an) / (a * (1 - a)), beta_q, fmpq(1, 3))
    up4 = min(beta_q, 1 - 3 * beta_q)

    def mu4_integrand(a, an):
        c = 1 - a
        return (mu4_inner_P(c / 3, c, an) - mu4_inner_P(beta, c, an)) / (c * a)

    mu4b = integral(mu4_integrand, zeta_q, up4)
    return dict(Tf=Tf, TF=TF, mu3b=mu3b, mu4b=mu4b, mu30=mu30)


def phiB(comp, c):
    return comp["Tf"] - comp["TF"] - arb(c) * (comp["mu3b"] / 2 + comp["mu4b"] / 2 + comp["mu30"])


def side_conditions(zeta, beta, theta, k):
    return {
        "zeta<beta<=1/3": zeta < beta <= fmpq(1, 3),
        "beta>max(1/4,(1-zeta)/4)": beta > max(fmpq(1, 4), (1 - zeta) / 4),
        "beta*k>1": beta * k > 1,
        "beta<theta<1-2/k": beta < theta < 1 - 2 / k,
        "4<=theta/zeta<=6": 4 <= theta / zeta <= 6,
        "(theta-zeta)/zeta<=5": (theta - zeta) / zeta <= 5,
        "zeta<=theta-3zeta<=beta": zeta <= theta - 3 * zeta <= beta,
        "zeta<1-3beta": zeta < 1 - 3 * beta,
    }


def float_check(zeta, beta, theta, c):
    """Independent floating-point evaluation from the original definitions (no closed forms)."""
    mp = mpmath
    mp.mp.dps = 30
    zeta, beta, theta, c = (mp.mpf(int(x.p)) / int(x.q) for x in (zeta, beta, theta, c))
    K = 2 * mp.e ** mp.euler

    def F(s):
        if s <= 3:
            return K / s
        return (K + mp.quad(lambda t: K * mp.log(t - 2) / (t - 1), [3, s])) / s

    def f(s):
        return (K * mp.log(3) + mp.quad(lambda t: F(t - 1), [4, s])) / s

    eg = mp.e ** (-mp.euler)
    tstar = theta - 3 * zeta
    Tf = eg / zeta * f(theta / zeta)
    TF = eg / zeta / 2 * mp.quad(lambda t: F((theta - t) / zeta) / t, [zeta, tstar, beta])
    mu3b = mp.quad(lambda a: mp.log((1 - a - beta) / beta) / (a * (1 - a)), [zeta, min(beta, 1 - 2 * beta)])
    mu30 = mp.quad(lambda a: mp.log((1 - 2 * a) / a) / (a * (1 - a)), [beta, mp.mpf(1) / 3])
    mu4b = mp.quad(lambda a: mp.quad(lambda b: mp.log((1 - a - 2 * b) / b) / (b * (1 - a - b)),
                                     [beta, (1 - a) / 3]) / a, [zeta, min(beta, 1 - 3 * beta)])
    comp = dict(Tf=Tf, TF=TF, mu3b=mu3b, mu4b=mu4b, mu30=mu30)
    comp["PhiB"] = Tf - TF - c * (mu3b / 2 + mu4b / 2 + mu30)
    return comp


def fmpq_str(x):
    return "%d/%d" % (int(x.p), int(x.q)) if x.q != 1 else str(int(x.p))


def fmt(x):
    return "%s  (ball radius %s)" % (x.mid().str(22, radius=False), x.rad().str(3, radius=False))


def exact(x):
    """Exact rational value of an exact binary arb (an endpoint)."""
    m, e = x.man_exp()
    m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** -e)


def dec_floor(x, d):
    v = exact(x.lower()) * 10 ** d
    return "%se-%d" % (int(v.p) // int(v.q), d)


def dec_ceil(x, d):
    v = exact(x.upper()) * 10 ** d
    return "%se-%d" % (-((-int(v.p)) // int(v.q)), d)


def main(prefix):
    points = [
        ("b", q("0.0908"), q("0.2837"), q("0.4635902"), q("4"), q("3.7285")),
        ("c", q("0.0902"), q("0.2791"), 1 - 2 / q("3.7032") - fmpq(1, 10 ** 6), q("3.9171"), q("3.7032")),
    ]
    lines, out, verdict = [], {"precision_bits": ctx.prec, "points": {}}, {}
    for name, zeta, beta, theta, c, k in points:
        sc = side_conditions(zeta, beta, theta, k)
        comp = components(zeta, beta, theta)
        val = phiB(comp, c)
        comp["PhiB"] = val
        fl = float_check(zeta, beta, theta, c)
        p3 = all(abs(float(fl[key]) - float(comp[key].mid())) <= float(comp[key].rad()) + 1e-12 for key in comp)
        lower = val.lower()
        passed = bool(lower > 0) and all(sc.values())
        verdict["P1" if name == "b" else "P2"] = passed
        verdict["P3_" + name] = p3
        lines.append("point (%s): zeta=%s beta=%s theta=%s c=%s k=%s" % (
            name, fmpq_str(zeta), fmpq_str(beta), fmpq_str(theta), fmpq_str(c), fmpq_str(k)))
        lines.append("  side conditions: " + ", ".join("%s %s" % (a, "ok" if v else "FAIL") for a, v in sc.items()))
        for key in ("Tf", "TF", "mu3b", "mu4b", "mu30", "PhiB"):
            lines.append("  %-5s %s   float %s" % (key, fmt(comp[key]), mpmath.nstr(fl[key], 18)))
        lines.append("  PhiB certified in [%s, %s]" % (dec_floor(val, 18), dec_ceil(val, 18)))
        lines.append("  lower endpoint > 0: %s" % passed)
        out["points"][name] = {
            "zeta": fmpq_str(zeta), "beta": fmpq_str(beta), "theta": fmpq_str(theta), "c": fmpq_str(c),
            "k": fmpq_str(k), "side_conditions": sc,
            "components": {key: {"mid": comp[key].mid().str(30), "rad": comp[key].rad().str(5)} for key in comp},
            "float_check": {key: mpmath.nstr(fl[key], 25) for key in fl},
            "PhiB_lower": dec_floor(val, 18), "PhiB_upper": dec_ceil(val, 18),
        }
    for key in ("P1", "P2", "P3_b", "P3_c"):
        lines.append("%s %s" % (key, "PASS" if verdict[key] else "FAIL"))
    out["verdict"] = verdict
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(prefix + ".txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    with open(prefix + ".json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1])

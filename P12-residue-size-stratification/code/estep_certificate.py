"""estep_certificate.py - the finite certificate of Lemma 13.6 (Section 13) of
"Residue-size stratification of upper-bound sieve constants".

The computation uses only IEEE-754 binary64 +, -, *, / and nextafter, with exact rational arithmetic for the
enclosures of pi and log 2, and 60-digit interval arithmetic (mpmath.iv) for the 176 values -log2 r.  This is the
arithmetic model (F1') of Section 10.2.  While the bounds are computed, every transcendental function of numpy and
of the math module is replaced by a function that raises, so a stray library call aborts the run.

Steps (Lemma 13.6 and the paragraph after it):
  1. pi_lo = math.pi is checked to lie below pi (Machin's series with its tail, exact rationals); ln2_lo, ln2_hi
     are adjacent doubles with ln2_lo <= log 2 <= ln2_hi (sum 1/(k 2^k) with its tail).
  2. For each of the 176 tilts t in Theta = Theta0 u 2 Theta0, Theta0 = {0.20, 0.21, ..., 1.30}, a piecewise
     linear h with nodes k/2^16 is built by 400 steps of the power iteration for U_t g(x) = (1/2) sum_i
     g_t((x+i)/2) g((x+i)/2), with g_t(x) = exp(-2 t sin^2(pi x)).  Upper bounds for g_t come from a lower
     bound for sin(pi x) (alternating Taylor sum to (pi x)^23/23!, rounding errors bounded and subtracted) and a
     lower bound for exp(w) (Taylor sum to w^40/40!, times 1 - 2^-44).  The rate r(t) is the largest ratio
     (upper bound of U_t h on a cell) / (minimum of h on the cell), times 1 + 2^-49, rounded up; kappa(t) is
     the lower end of an interval enclosure of -log2 r(t), rounded down.  H(t) = max h / min h.
  3. A is the successor (nextafter upward) of the double nearest to (1 - c)/ln2_lo, c = 0.743399, so
     A >= (1 - c)/log 2; gamma = max_{t in Theta0} (kappa(t) - A t) - 1e-13; v0' = (1 + gamma)/4 - 0.015 - 1e-9.
  4. (R1) and (R2) are checked on cells of width 0.0025 starting at v0' (and at y = 0), with 5/9 replaced by
     q_plus = 5/9 + 2e-9 and every margin lowered by 1e-12.  For each cell the tilt with the largest margin is
     recorded as its witness.

Usage:
    python estep_certificate.py            # recompute everything; writes ../results/estep_certificate.{json,txt}
    python estep_certificate.py --verify   # re-check (R1), (R2), A and gamma from the stored kappa table and
                                           # witnesses alone (no power iteration); a few seconds
Requirements: Python 3.8+, numpy, mpmath.  One thread is enough; the full run takes a few minutes.
Every double in the JSON file is written by json (shortest round-trip repr), so it is the exact value.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(os.path.dirname(HERE), "results")
G = 1 << 16
TS = np.round(np.arange(0.20, 1.3001, 0.01), 2)          # Theta0: 111 doubles, each nearest its decimal
U52 = float.fromhex("0x1p-52")
F44 = float.fromhex("0x1p-44")
F49 = float.fromhex("0x1p-49")
PI_LO = math.pi
C_DEC = Fr("0.743399")
QHI = 5.0 / 9.0 + 2e-9
PADM = 1e-12
STEP = 0.0025
LINES = []


def out(s=""):
    print(s, flush=True)
    LINES.append(s)


# ------------------------------------------------------------------ step 1: rational enclosures
def atan_inv(n, terms):
    """arctan(1/n) between two consecutive partial sums of its alternating series"""
    s, ps = Fr(0), []
    for k in range(terms + 1):
        s += Fr((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
        ps.append(s)
    a, b = ps[-2], ps[-1]
    return min(a, b), max(a, b)


def pi_enclosure():
    a5, b5 = atan_inv(5, 30)
    a239, b239 = atan_inv(239, 12)
    return 16 * a5 - 4 * b239, 16 * b5 - 4 * a239


def ln2_enclosure(n=120):
    s = sum(Fr(1, k * 2 ** k) for k in range(1, n + 1))
    return s, s + Fr(1, (n + 1) * 2 ** n)


def ln2_doubles():
    lo, hi = ln2_enclosure()
    d = float(lo)
    while Fr(d) > lo:
        d = math.nextafter(d, 0.0)
    return d, math.nextafter(d, 1.0), lo, hi


NP_NAMES = ("exp", "cos", "sin", "tan", "log", "log2", "log10", "log1p", "expm1", "power", "sqrt", "arctan")
MATH_NAMES = ("exp", "cos", "sin", "tan", "log", "log2", "log10", "log1p", "expm1", "pow", "sqrt", "atan")


class LibmGuard(object):
    """replaces the transcendental functions of numpy and math by functions that raise"""
    def __enter__(self):
        self.saved = [(np, n, getattr(np, n)) for n in NP_NAMES] + [(math, n, getattr(math, n)) for n in MATH_NAMES]
        for mod, n, _ in self.saved:
            def boom(*a, _n=n, _m=mod.__name__, **k):
                raise RuntimeError("library function %s.%s called" % (_m, _n))
            setattr(mod, n, boom)
        return self

    def __exit__(self, *exc):
        for mod, n, f in self.saved:
            setattr(mod, n, f)
        return False


# ------------------------------------------------------------------ step 2: the rates
def sin2_lower():
    """lower bounds of sin^2(pi k/(2G)), k = 0..G"""
    k = np.arange(G + 1, dtype=np.float64)
    phi = np.nextafter(PI_LO * k, 0.0) * (1.0 / (2 * G))         # <= pi k/(2G); the scaling is exact
    q = phi * phi
    term = phi.copy()
    s = phi.copy()
    eb = 12.0 * phi
    for j in range(1, 12):
        term = term * q / float((2 * j) * (2 * j + 1))
        s = s - term if j % 2 == 1 else s + term
        eb = eb + (3.0 * j + 12.0) * term
    slo = np.nextafter(s - 1.1 * U52 * eb, 0.0)
    slo = np.maximum(slo, 0.0)
    return np.nextafter(slo * slo, 0.0)


def g_upper(t, sq):
    """upper bounds of g_t = exp(-2 t sin^2) on the grid of distances k/(2G) to the integers"""
    w = np.nextafter((2.0 * t) * sq, 0.0)                         # <= 2 t sin^2
    term = np.ones_like(w)
    s = np.ones_like(w)
    for k in range(1, 41):
        term = term * w / float(k)
        s = s + term
    elo = np.nextafter(s * (1.0 - F44), 0.0)                     # <= exp(w)
    g = np.nextafter(1.0 / elo, np.inf)
    return np.minimum(g, 1.0)


def rate(t, sq, iters=400):
    """(r(t), H(t)): the certified rate and max h / min h"""
    gu = g_upper(t, sq)
    k = np.arange(G)
    gz, hj0, hj1, ev, gmax = [], [], [], [], []
    for i in (0, 1):
        idx2 = k + i * G
        gz.append(gu[np.minimum(idx2, 2 * G - idx2)])
        gmax.append(gu[np.minimum(idx2, 2 * G - idx2 - 1)])
        j = idx2 // 2
        hj0.append(j % G)
        hj1.append((j + 1) % G)
        ev.append((idx2 % 2) == 0)
    h = np.ones(G)
    for _ in range(iters):
        res = np.zeros(G)
        for i in (0, 1):
            hz = np.where(ev[i], h[hj0[i]], 0.5 * (h[hj0[i]] + h[hj1[i]]))
            res += 0.5 * gz[i] * hz
        h = res / res.max()
    upper = np.zeros(G)
    for i in (0, 1):
        upper = upper + (0.5 * gmax[i]) * np.maximum(h[hj0[i]], h[hj1[i]])
    lower = np.minimum(h, np.roll(h, -1))
    assert lower.min() > 0.0
    r = float(np.max(upper / lower))
    r = float(np.nextafter(r * (1.0 + F49), np.inf))
    return r, float(h.max() / h.min())


def kappa_from_r(r):
    mp.iv.dps = 60
    x = mp.iv.mpf(r)
    kap = -mp.iv.log(x) / mp.iv.log(2)
    lo = float(mp.mpf(kap.a))
    return math.nextafter(lo, -math.inf)


# ------------------------------------------------------------------ steps 3-4: A, gamma and the cells
def a_value(ln2lo):
    return math.nextafter(float((1 - C_DEC) / Fr(ln2lo)), math.inf)


def cells(KN, ln2lo, witness=None):
    """the check of (R1), (R2).  KN: tilt -> kappa.  witness: None (choose the best tilt per cell) or the stored
    lists, in which case the stored tilt is used and its margin returned."""
    A = a_value(ln2lo)
    k1 = np.array([KN[x] for x in TS])
    k2 = np.array([KN[round(2 * x, 2)] for x in TS])
    gam = float(np.max(k1 - A * TS)) - 1e-13
    vlo = (1.0 + gam) / 4.0 - 0.015 - 1e-9
    tix = {float(x): i for i, x in enumerate(TS)}
    r1, r2 = [], []
    vs = np.append(np.arange(vlo, 0.5, STEP), 0.5)
    for n, (va, vb) in enumerate(zip(vs[:-1], vs[1:])):
        def mg(v):
            return (1 - 2 * v) * k1 + v * k2 - A * TS - max(1 - 2 * v, QHI - v)
        m = np.minimum(mg(va), mg(vb)) - PADM
        bi = int(np.argmax(m)) if witness is None else tix[witness["R1"][n][2]]
        r1.append([float(va), float(vb), float(TS[bi]), float(m[bi])])
    vs2 = np.append(np.arange(vlo, QHI + 0.01, STEP), QHI + 0.01)
    n = 0
    for va, vb in zip(vs2[:-1], vs2[1:]):
        ymax = min(vb, 1.0 - va) + 1e-12
        ys = np.append(np.arange(0.0, ymax, STEP), ymax)
        for ya, yb in zip(ys[:-1], ys[1:]):
            need = min(yb, max(QHI - va, 0.0))
            cs = [(1 - y - v) * k1 + y * k2 - A * TS for y in (ya, yb) for v in (va, vb)]
            m = np.min(np.array(cs), axis=0) - need - PADM
            bi = int(np.argmax(m)) if witness is None else tix[witness["R2"][n][4]]
            r2.append([float(ya), float(yb), float(va), float(vb), float(TS[bi]), float(m[bi])])
            n += 1
    return {"A": A, "gamma": gam, "v0": vlo, "R1": r1, "R2": r2,
            "R1_min": min(x[3] for x in r1), "R2_min": min(x[5] for x in r2)}


# ------------------------------------------------------------------ main
def compute():
    t0 = time.time()
    plo, phi_ = pi_enclosure()
    l2lo, l2hi, l2lo_q, l2hi_q = ln2_doubles()
    ok_pi = Fr(PI_LO) < plo
    ok_l2 = Fr(l2lo) <= l2lo_q and Fr(l2hi) >= l2hi_q
    tset = sorted(set([round(x, 2) for x in TS] + [round(2 * x, 2) for x in TS]))
    ok_t = all(round(2 * x, 2) == 2 * x for x in TS) and len(tset) == 176
    out("estep_certificate.py: Lemma 13.6 under (F1')")
    out("pi_lo = %r < pi: %s; ln2 in [%r, %r]: %s; 176 tilts, 2t exact: %s" % (PI_LO, ok_pi, l2lo, l2hi, ok_l2, ok_t))
    if not (ok_pi and ok_l2 and ok_t):
        out("enclosure check FAILED")
        return 1
    RR, HR = {}, {}
    with LibmGuard():
        sq = sin2_lower()
        for x in tset:
            RR[x], HR[x] = rate(x, sq)
    KN = {x: kappa_from_r(RR[x]) for x in tset}
    with LibmGuard():
        cc = cells(KN, l2lo)
    hmax = max(HR.values())
    ok = cc["R1_min"] > 0 and cc["R2_min"] > 0 and hmax <= 18.72
    out("rates computed in %.1f s; max H(t) = %.6f (<= 18.72: %s)" % (time.time() - t0, hmax, hmax <= 18.72))
    out("A = %r (hex %s); gamma = %r; v0' = %r" % (cc["A"], cc["A"].hex(), cc["gamma"], cc["v0"]))
    out("(R1): %d cells, smallest margin %r; (R2): %d cells, smallest margin %r" % (
        len(cc["R1"]), cc["R1_min"], len(cc["R2"]), cc["R2_min"]))
    out("Lemma 13.6 numbers: H <= 18.72, gamma >= 0.5356559216, v0' >= 0.3689139794, margins >= 0.048043: %s" % (
        hmax <= 18.72 and cc["gamma"] >= 0.5356559216 and cc["v0"] >= 0.3689139794 and
        min(cc["R1_min"], cc["R2_min"]) >= 0.048043))
    out("certificate %s" % ("VALID" if ok else "FAILED"))
    res = {"model": "F1'", "c": "0.743399", "q_plus": QHI, "pi_lo": PI_LO, "ln2_lo": l2lo, "ln2_hi": l2hi,
           "grid": G, "iterations": 400, "cell_width": STEP,
           "tilts": [{"t": x, "r": RR[x], "r_hex": RR[x].hex(), "kappa": KN[x], "kappa_hex": KN[x].hex(),
                      "H": HR[x]} for x in tset],
           "A": cc["A"], "A_hex": cc["A"].hex(), "gamma": cc["gamma"], "v0": cc["v0"],
           "R1_min": cc["R1_min"], "R2_min": cc["R2_min"], "H_max": hmax, "valid": ok,
           "R1_cells_columns": ["v_lo", "v_hi", "t", "margin"], "R1": cc["R1"],
           "R2_cells_columns": ["y_lo", "y_hi", "v_lo", "v_hi", "t", "margin"], "R2": cc["R2"]}
    os.makedirs(OUTDIR, exist_ok=True)
    with open(os.path.join(OUTDIR, "estep_certificate.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, separators=(",", ":"))
    with open(os.path.join(OUTDIR, "estep_certificate.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(LINES) + "\n")
    return 0 if ok else 1


def verify():
    with open(os.path.join(OUTDIR, "estep_certificate.json"), encoding="utf-8") as f:
        st = json.load(f)
    l2lo, l2hi, l2lo_q, l2hi_q = ln2_doubles()
    ok_l2 = Fr(l2lo) <= l2lo_q and st["ln2_lo"] == l2lo
    KN = {round(d["t"], 2): d["kappa"] for d in st["tilts"]}
    # the stored kappa is a lower bound of -log2 r for the stored r
    mp.iv.dps = 60
    ok_k = all(mp.mpf(d["kappa"]) <= (-mp.iv.log(mp.iv.mpf(d["r"])) / mp.iv.log(2)).a for d in st["tilts"])
    with LibmGuard():
        cc = cells(KN, l2lo, witness=st)
    same = (cc["A"] == st["A"] and cc["gamma"] == st["gamma"] and cc["v0"] == st["v0"] and
            [x[:3] for x in cc["R1"]] == [x[:3] for x in st["R1"]] and
            [x[:5] for x in cc["R2"]] == [x[:5] for x in st["R2"]])
    pos = cc["R1_min"] > 0 and cc["R2_min"] > 0
    out("verify: ln2_lo %s; kappa <= -log2 r at all %d tilts: %s; cells, A, gamma reproduced: %s; all margins "
        "positive: %s (R1 %r, R2 %r)" % (ok_l2, len(st["tilts"]), ok_k, same, pos, cc["R1_min"], cc["R2_min"]))
    good = ok_l2 and ok_k and same and pos
    out("certificate %s" % ("VALID" if good else "FAILED"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(verify() if "--verify" in sys.argv else compute())

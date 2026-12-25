"""k5_certificate.py - the finite certificates of Section 15 (five powers of two) of
"Residue-size stratification of upper-bound sieve constants".

Arithmetic model (F1') of Section 10.2, as for estep_certificate.py, from which this script imports the bounds for
g_t, the enclosures of pi and log 2, the interval enclosure of -log2 r and the library guard.  While the bounds are
computed, every transcendental function of numpy and of the math module is replaced by a function that raises.

Part 1 (directional rates).  For the 33 directions phi_k = k/64, k = 0..32, and the 96 tilts
  Theta_D' = Theta_D u 2 Theta_D,  Theta_D = {j/16 : 1 <= j <= 48} u {j/8 : 25 <= j <= 48},
  a piecewise linear h > 0 with nodes i/2^16 is built by 400 steps of the power iteration for
  U_{t,phi} h(y) = (1/2) sum_i g_t((y+i)/2 - phi) h((y+i)/2), and the rate r_k(t) is checked cell by cell as in
  estep_certificate.py, with the weight translated by phi_k (phi_k 2^17 = 2048 k is an integer, so every translated
  distance to the integers is exact).  kappa_k(t) is the lower end of an interval enclosure of -log2 r_k(t), rounded
  down.
Part 2 (window bound).  For each direction, w(s) is the double above 1 - 2 sin^2(pi d_s)_lower, where d_s is the
  distance from phi_k to the closed interval [s 2^-16, (s+1) 2^-16]; so w(s) >= cos 2 pi (x - phi_k) there.  The value
  iteration F_0 = 0, F_{n+1}(s) = w(s) + max_b F_n((2s mod 2^16) + b) runs in binary64 to n = K + p, K = p = 2000; each
  step has one rounding and |F_n| <= n, so the computed F_n are within n^2 2^-53 of the exact ones and the computed
  max_s (F_{K+p} - F_K)(s)/p is within 1.8e-12 of the exact one.  M_k is that maximum plus 1e-9, rounded up.
Part 3 (supports and the cell checks).  ln2_lo is the largest double below log 2 and ln2_hi the next double.  c_k is
  the least multiple of 1e-7 with gamma_k = max_t [kappa_k(t) - t (1 - c_k)/ln2_lo] >= 13/25 (exact rationals), and
  sigma = min_k gamma_k - 13/25.  A_k is the double above the double nearest (1 - c_k)/ln2_lo, and
  kw_k(t) = max(0, t (1 - M_k)/ln2_hi).  (R1-D) and (R2-D) are checked on cells of width 0.0025 starting at
  v0 = 147/400 - 1e-9 (and at y = 0), with q_plus = 5/9 + 2e-9 and every margin lowered by 1e-12; for each cell some
  base tilt and one option must give a positive margin.  The same check with kw = 0 is reported.
Part 4 (the criterion).  Gram bounds G_1 = C0 R0 - 1 + ln2_hi/2 and G_l = C0 (D_l + tail) - 1 (l = 2, 3, 4), where
  D_l = 1 + sum_{3 <= m <= 4000, m odd squarefree} f(m) P_m(l) is computed exactly (P_m(l) = sum_x N_l(x)^2 / e^{2l},
  N_l the l-fold count of 2^{a_1} + ... + 2^{a_l} mod m, e = ord_m 2; each term f(m) P_m(l) rounded up to 1e-30) and
  tail = R0 - 1 - sum_{3 <= m <= 4000} f(m)/e(m) (terms rounded down) bounds sum_{m > 4000} f(m) P_m(l).
  gamma_K = min over l + l' = K of sqrt(G_l G_l'), rounded up.  The outer polygon D'' has rational normals within 5e-16
  of (cos, sin)(2 pi k/64) (interval arithmetic, 50 digits) and supports c_k + 2 eps_k R rounded up to 1e-15,
  R = 0.732704275 >= max c_k / cos(pi/64).  For p(u) = c2 + c3 u + c4 u^2 + c5 u^3 (the coefficients below) and q,
  q^2 - |p|^2 on every edge of D'' is a polynomial of degree 6 in the edge parameter, shown nonnegative on [0, 1] by
  its Bernstein coefficients (exact, with subdivision if needed).  Finally
      V = (q Cbar2 + sum_K |c_K| gamma_K) / sum_K c_K,   Cbar2 = (1/2)(C1 - 2) C0 R0 + (5/9 + 2e-9) ln2_hi / 2,
  with R0 = 1.937329, C0 = 0.6601618164, exactly, at C1 = 6.749476 and 6.645022, and the largest C1 with V < 1.

Usage:
    python k5_certificate.py            # recompute; writes ../results/k5_certificate.{json,txt}
    python k5_certificate.py --verify   # parts 3 and 4 again from the stored rates, kappa and M (no power iteration)
Requirements: Python 3.8+, numpy, numba, mpmath.  The full run takes a few minutes on 4 threads (NUMBA_NUM_THREADS);
the verify run about a minute.  Every double in the JSON file is written by json (shortest round-trip repr).
"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp
from mpmath import libmp
from numba import njit, prange

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import estep_certificate as ec

OUTDIR = os.path.join(os.path.dirname(HERE), "results")
G = ec.G                                            # 2^16 cells
ITERS = 400
NDIR = 33
SH = (2 * G) // 64                                  # phi_k in units of 2^-17
TS1 = [j / 16.0 for j in range(1, 49)] + [j / 8.0 for j in range(25, 49)]
TILTS = sorted(set(TS1 + [2.0 * t for t in TS1]))
RATE = Fr(13, 25)
THETA_I = Fr(151, 200)
QHI = 5.0 / 9.0 + 2e-9
PADM = 1e-12
STEP = 0.0025
VLO = 0.3675 - 1e-9
ETA_PRINTED = 0.036357
ELL = 16
KDP = 2000
F49 = float.fromhex("0x1p-49")
M_HEAD = 4000
R0_UP = Fr("1.937329")
C0_UP = Fr("0.6601618164")
EPS0 = Fr(1, 10 ** 9)
DEN = 10 ** 30
CERT_C = [Fr(-1888851, 10 ** 9), Fr(-2995411, 5 * 10 ** 7), Fr(-401728483, 5 * 10 ** 8), Fr(1865254037, 10 ** 9)]
CERT_Q = Fr(256096633, 10 ** 9)
C1S = {"6.749476": Fr("6.749476"), "6.645022": Fr("6.645022")}
LINES = []


def out(s=""):
    print(s, flush=True)
    LINES.append(s)


# ------------------------------------------------------------------ part 1: directional rates
@njit(parallel=True, cache=True, nogil=True)
def kappa_r(GU, tidx, shifts, G, iters):
    nt = tidx.size
    rout = np.empty(nt)
    hrat = np.empty(nt)
    hmn = np.empty(nt)
    for q in prange(nt):
        gu = GU[tidx[q]]
        s = shifts[q]
        G2 = 2 * G
        gz0 = np.empty(G)
        gz1 = np.empty(G)
        gm0 = np.empty(G)
        gm1 = np.empty(G)
        for k in range(G):
            for i in range(2):
                idx2 = k + i * G
                ip = (idx2 - s) % G2
                a = ip if ip < G2 - ip else G2 - ip
                b = ip if ip < G2 - ip - 1 else G2 - ip - 1
                if i == 0:
                    gz0[k] = gu[a]
                    gm0[k] = gu[b]
                else:
                    gz1[k] = gu[a]
                    gm1[k] = gu[b]
        h = np.ones(G)
        res = np.empty(G)
        for it in range(iters):
            mx = 0.0
            for k in range(G):
                j0 = k // 2
                if k % 2 == 0:
                    hz0 = h[j0 % G]
                else:
                    hz0 = 0.5 * (h[j0 % G] + h[(j0 + 1) % G])
                idx2 = k + G
                j1 = idx2 // 2
                if idx2 % 2 == 0:
                    hz1 = h[j1 % G]
                else:
                    hz1 = 0.5 * (h[j1 % G] + h[(j1 + 1) % G])
                v = (0.5 * gz0[k]) * hz0
                v = v + (0.5 * gz1[k]) * hz1
                res[k] = v
                if v > mx:
                    mx = v
            for k in range(G):
                h[k] = res[k] / mx
        rmax = 0.0
        hmin = 1e300
        hmax = 0.0
        for k in range(G):
            j0 = k // 2
            idx2 = k + G
            j1 = idx2 // 2
            up = (0.5 * gm0[k]) * max(h[j0 % G], h[(j0 + 1) % G])
            up = up + (0.5 * gm1[k]) * max(h[j1 % G], h[(j1 + 1) % G])
            lo = min(h[k], h[(k + 1) % G])
            rr = up / lo
            if rr > rmax:
                rmax = rr
            if h[k] < hmin:
                hmin = h[k]
            if h[k] > hmax:
                hmax = h[k]
        rout[q] = rmax
        hrat[q] = hmax / hmin
        hmn[q] = hmin
    return rout, hrat, hmn


# ------------------------------------------------------------------ part 2: window bound
@njit(parallel=True, cache=True, nogil=True)
def value_iteration(W, K, p):
    nd, S = W.shape
    lam = np.empty(nd)
    rng = np.empty(nd)
    for q in prange(nd):
        w = W[q]
        F = np.zeros(S)
        Fn = np.empty(S)
        FK = np.empty(S)
        for it in range(K + p):
            for s in range(S):
                a = (2 * s) % S
                x = F[a]
                y = F[a + 1]
                Fn[s] = w[s] + (x if x > y else y)
            for s in range(S):
                F[s] = Fn[s]
            if it == K - 1:
                for s in range(S):
                    FK[s] = F[s]
        mx = -1e300
        lo = 1e300
        hi = -1e300
        for s in range(S):
            d = F[s] - FK[s]
            if d > mx:
                mx = d
            if FK[s] < lo:
                lo = FK[s]
            if FK[s] > hi:
                hi = FK[s]
        lam[q] = mx / p
        rng[q] = hi - lo
    return lam, rng


def cylinder_weights(sq):
    S = 1 << ELL
    M = 2 * G                                       # units of 2^-17; cylinder s = [2s, 2s + 2]
    s = np.arange(S, dtype=np.int64)
    W = np.empty((NDIR, S))
    for k in range(NDIR):
        c = k * SH
        off = (c - 2 * s) % M
        inside = off <= 2
        d1 = (2 * s - c) % M
        d2 = (c - 2 * s - 2) % M
        dist = np.where(inside, 0, np.minimum(d1, d2))
        w = np.nextafter(1.0 - 2.0 * sq[dist], np.inf)
        W[k] = np.minimum(w, 1.0)
    return W


# ------------------------------------------------------------------ part 3: supports and cells
def supports(KAP, ln2lo_fr):
    sup = []
    for k in range(NDIR):
        best = min(1 - (Fr(KAP[k][t]) - RATE) * ln2lo_fr / Fr(t) for t in TILTS)
        ck = Fr(math.ceil(best * 10 ** 7), 10 ** 7)
        gam = max(Fr(KAP[k][t]) - Fr(t) * (1 - ck) / ln2lo_fr for t in TILTS)
        sup.append((ck, gam))
    return sup


def cell_check(kap, ck, Mk, ln2lo_fr, ln2hi, use_window=True):
    A = math.nextafter(float((1 - ck) / ln2lo_fr), math.inf)
    t = np.array(TS1)
    k1 = np.array([kap[x] for x in TS1])
    k2 = np.array([kap[2.0 * x] for x in TS1])
    s = np.maximum((t * (1.0 - Mk)) / ln2hi, 0.0) if use_window else np.zeros_like(t)
    At = A * t
    # (R1-D): v in [v0, 1/2], options (a) and (c)
    worst1 = (9.0, None)
    vs = np.append(np.arange(VLO, 0.5, STEP), 0.5)
    for va, vb in zip(vs[:-1], vs[1:]):
        ra = max(1 - 2 * va, QHI - va)
        rb = max(1 - 2 * vb, QHI - vb)
        oa = np.minimum((1 - 2 * va) * k1 + va * k2 - At - ra, (1 - 2 * vb) * k1 + vb * k2 - At - rb)
        oc = np.minimum((1 - va) * k1 + s * va - At - ra, (1 - vb) * k1 + s * vb - At - rb)
        m = float(max(oa.max(), oc.max())) - PADM
        if m < worst1[0]:
            worst1 = (m, (float(va), float(vb)))
    # (R2-D): v in [v0, q_plus + 0.01], 0 <= y <= min(v, 1 - v), options (b) or (d), (c), (d)
    worst2 = (9.0, None)
    vs2 = np.append(np.arange(VLO, QHI + 0.01, STEP), QHI + 0.01)
    kmax = np.maximum(k2, 2 * s)
    ncell = 0
    for va, vb in zip(vs2[:-1], vs2[1:]):
        ymax = min(vb, 1.0 - va) + 1e-12
        ys = np.append(np.arange(0.0, ymax, STEP), ymax)
        ya, yb = ys[:-1][:, None], ys[1:][:, None]
        need = np.minimum(yb[:, 0], max(QHI - va, 0.0))
        c1 = [(1 - v - y) * k1 + kmax * y + s * (v - y) for y in (ya, yb) for v in (va, vb)]
        c2 = [(1 - v) * k1 + s * v + 0.0 * ya for v in (va, vb)]
        c3 = [(1 - v - y) * k1 + s * (v + y) for y in (ya, yb) for v in (va, vb)]
        o1 = np.min(np.array(c1), axis=0) - At
        o2 = np.min(np.array(c2), axis=0) - At
        o3 = np.min(np.array(c3), axis=0) - At
        best = np.maximum(np.maximum(o1.max(axis=1), o2.max(axis=1)), o3.max(axis=1))
        mrow = best - need - PADM
        ncell += mrow.size
        i = int(np.argmin(mrow))
        if mrow[i] < worst2[0]:
            worst2 = (float(mrow[i]), (float(ya[i, 0]), float(yb[i, 0]), float(va), float(vb)))
    return {"A": A, "R1_min": worst1[0], "R1_cell": worst1[1], "R1_cells": len(vs) - 1,
            "R2_min": worst2[0], "R2_cell": worst2[1], "R2_cells": ncell,
            "pass": bool(min(worst1[0], worst2[0]) > 0)}


def part3(KAP, Mup, ln2lo, ln2hi):
    lf = Fr(ln2lo)
    with ec.LibmGuard():
        SUP = supports(KAP, lf)
        CHK = [cell_check(KAP[k], SUP[k][0], Mup[k], lf, ln2hi) for k in range(NDIR)]
        NOW = [cell_check(KAP[k], SUP[k][0], Mup[k], lf, ln2hi, use_window=False) for k in range(NDIR)]
    sigma = min(g for _, g in SUP) - RATE
    return SUP, CHK, NOW, sigma


# ------------------------------------------------------------------ part 4: the criterion
def up(x, d=DEN):
    return Fr(-((-x.numerator * d) // x.denominator), d)


def down(x, d=DEN):
    return Fr((x.numerator * d) // x.denominator, d)


def sqrt_up(x):
    d = 10 ** 12
    s = math.isqrt(math.ceil(x * d * d)) + 1
    r = Fr(s, d)
    assert r * r >= x
    return r


def dhi(x, nd=6):
    q = 10 ** nd
    return "%.*f" % (nd, Fr(-((-x.numerator * q) // x.denominator), q))


def odd_squarefree(n):
    """odd squarefree m in [3, n] with the products of p - 2 over their prime factors"""
    m = np.arange(n + 1)
    ok = (m % 2 == 1) & (m >= 3)
    den = np.ones(n + 1, dtype=np.int64)
    for p in range(3, n + 1, 2):                   # primes p <= n (a few hundred)
        if all(p % d for d in range(3, math.isqrt(p) + 1, 2)):
            ok[p * p::p * p] = False
            den[p::p] *= p - 2
    ms = np.flatnonzero(ok)
    return ms, den[ms]


def orbit2(m):
    o = [1]
    x = 2 % m
    while x != 1:
        o.append(x)
        x = 2 * x % m
    return np.array(o, dtype=np.int64)


@njit(cache=True)
def conv_orbit(N, orb, m):
    M = np.zeros(m, np.int64)
    for x in range(m):
        if N[x] != 0:
            for a in orb:
                M[(x + a) % m] += N[x]
    return M


def gram_heads():
    ms, dens = odd_squarefree(M_HEAD)
    H = {2: Fr(0), 3: Fr(0), 4: Fr(0)}
    S1 = Fr(0)
    for m, dm in zip(ms.tolist(), dens.tolist()):
        f = Fr(1, dm)
        orb = orbit2(m)
        e = int(orb.size)
        S1 += down(f / e)
        N = np.zeros(m, np.int64)
        N[orb] = 1
        for l in (2, 3, 4):
            N = conv_orbit(N, orb, m)
            No = N.astype(object)
            H[l] += up(f * Fr(int((No * No).sum()), e ** (2 * l)))
    heads = {l: 1 + H[l] for l in H}
    tail = R0_UP - (1 + S1)
    return heads, tail


def gram(heads, tail, ln2hi):
    Gm = {1: C0_UP * R0_UP - 1 + ln2hi / 2}
    for l in (2, 3, 4):
        Gm[l] = C0_UP * (heads[l] + tail) - 1
    gam = {}
    for K in range(2, 6):
        best = None
        for l in range(1, K):
            lp = K - l
            if l <= lp <= 4:
                v = sqrt_up(Gm[l] * Gm[lp])
                best = v if best is None or v < best else best
        gam[K] = best
    return Gm, gam


def ends(iv):
    a, b = iv._mpi_
    return Fr(*libmp.to_rational(a)), Fr(*libmp.to_rational(b))


def outer_polygon(cs_):
    mp.iv.dps = 50
    a_, b_, eps = [], [], []
    for k in range(64):
        th = 2 * mp.iv.pi * k / 64
        ca, cb = ends(mp.iv.cos(th))
        sa, sb = ends(mp.iv.sin(th))
        a = Fr(round(ca * 10 ** 15), 10 ** 15)
        b = Fr(round(sa * 10 ** 15), 10 ** 15)
        a_.append(a)
        b_.append(b)
        eps.append(max(abs(a - ca), abs(a - cb), abs(b - sa), abs(b - sb)))
    clo = ends(mp.iv.cos(mp.iv.pi / 64))[0]
    R = up(max(cs_) / clo, 10 ** 9)
    hp = [up(cs_[min(k, 64 - k)] + 2 * eps[k] * R, 10 ** 15) for k in range(64)]
    verts = [(Fr(-2), Fr(-2)), (Fr(2), Fr(-2)), (Fr(2), Fr(2)), (Fr(-2), Fr(2))]
    for k in range(64):
        verts = clip(verts, a_[k], b_[k], hp[k])
    inside = all(a_[k] * v[0] + b_[k] * v[1] <= hp[k] for v in verts for k in range(64))
    return verts, R, max(eps), inside


def clip(poly, a, b, c):
    outp = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        fp = a * P[0] + b * P[1] - c
        fq = a * Q[0] + b * Q[1] - c
        if fp <= 0:
            outp.append(P)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            outp.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    return outp


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def poly_edge(cc, A, B):
    """|p(A + s(B - A))|^2 as real coefficients in s; p(u) = sum_j cc[j] u^j."""
    D = (B[0] - A[0], B[1] - A[1])
    pw = [[(Fr(1), Fr(0))]]
    for j in range(1, len(cc)):
        prev = pw[-1]
        new = [(Fr(0), Fr(0))] * (len(prev) + 1)
        for i, z in enumerate(prev):
            za = cmul(z, A)
            zd = cmul(z, D)
            new[i] = (new[i][0] + za[0], new[i][1] + za[1])
            new[i + 1] = (new[i + 1][0] + zd[0], new[i + 1][1] + zd[1])
        pw.append(new)
    deg = len(cc) - 1
    re = [Fr(0)] * (deg + 1)
    im = [Fr(0)] * (deg + 1)
    for j, cj in enumerate(cc):
        for i, z in enumerate(pw[j]):
            re[i] += cj * z[0]
            im[i] += cj * z[1]
    f = [Fr(0)] * (2 * deg + 1)
    for i in range(deg + 1):
        for j in range(deg + 1):
            f[i + j] += re[i] * re[j] + im[i] * im[j]
    return f


def bernstein(a):
    n = len(a) - 1
    return [sum(Fr(math.comb(i, j), math.comb(n, j)) * a[j] for j in range(i + 1)) for i in range(n + 1)]


def casteljau(b):
    n = len(b) - 1
    left, right = [b[0]], [b[n]]
    cur = list(b)
    for _ in range(1, n + 1):
        cur = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[-1])
    return left, right[::-1]


def nonneg_on_unit(a, maxdepth=40):
    stack = [(bernstein(a), 0)]
    pieces = 0
    while stack:
        b, d = stack.pop()
        pieces += 1
        if min(b) >= 0:
            continue
        if b[0] < 0 or b[-1] < 0 or d >= maxdepth:
            return False, pieces
        L, R = casteljau(b)
        stack.append((L, d + 1))
        stack.append((R, d + 1))
    return True, pieces


def check_q(cc, q, verts):
    tot = 0
    for i in range(len(verts)):
        f = poly_edge(cc, verts[i], verts[(i + 1) % len(verts)])
        g = [-x for x in f]
        g[0] += q * q
        ok, pcs = nonneg_on_unit(g)
        tot += pcs
        if not ok:
            return False, tot, i
    return True, tot, None


def price(C1, ln2hi):
    return Fr(1, 2) * (C1 - 2) * C0_UP * R0_UP + (Fr(5, 9) + 2 * EPS0) * ln2hi / 2


def part4(cks, ln2hi_fr):
    verts, R, emax, inside = outer_polygon(cks)
    conv_orbit(np.zeros(3, np.int64), np.array([1, 2], np.int64), 3)                      # compile outside the guard
    with ec.LibmGuard():
        heads, tail = gram_heads()
        Gm, gam = gram(heads, tail, ln2hi_fr)
        okq, pieces, _ = check_q(CERT_C, CERT_Q, verts)
        sharp, _, ebad = check_q(CERT_C, CERT_Q * Fr(999, 1000), verts)
        cK = dict(zip((2, 3, 4, 5), CERT_C))
        p1 = sum(CERT_C)
        lin = sum(abs(cK[K]) * gam[K] for K in cK)
        vals = {n: (price(C1, ln2hi_fr) * CERT_Q + lin) / p1 for n, C1 in C1S.items()}
        rhs = (p1 - lin) / CERT_Q
        c1max = 2 + 2 * (rhs - (Fr(5, 9) + 2 * EPS0) * ln2hi_fr / 2) / (C0_UP * R0_UP)
    signs = all(c <= 0 for c in CERT_C[:3]) and CERT_C[3] > 0 and p1 > 0
    return {"verts": len(verts), "R": R, "eps_max": emax, "vertices_inside": inside, "heads": heads, "tail": tail,
            "G": Gm, "gamma": gam, "edge_check": okq, "pieces": pieces, "fails_at_0.999q": not sharp,
            "fail_edge": ebad, "P1": p1, "signs": signs, "V": vals, "C1_max": c1max}


# ------------------------------------------------------------------ report
def report(SUP, CHK, NOW, sigma, Mup, P4):
    out("Part 3: supports, window constants and cells")
    for k in range(NDIR):
        c = CHK[k]
        out("  k=%2d  c_k=%s  gamma_k-13/25=%.3e  M_k=%.9f  (R1-D) %.9f  (R2-D) %.9f  without window: (R2-D) %.6f" % (
            k, "%.7f" % float(SUP[k][0]), float(SUP[k][1] - RATE), Mup[k], c["R1_min"], c["R2_min"],
            NOW[k]["R2_min"]))
    eta = min(min(c["R1_min"], c["R2_min"]) for c in CHK)
    allpass = all(c["pass"] for c in CHK)
    fails = [k for k in range(NDIR) if NOW[k]["R2_min"] <= 0]
    out("  sigma = min_k gamma_k - 13/25 = %s = %.10e" % (sigma, float(sigma)))
    out("  all 33 directions pass: %s; smallest margin %r (>= %s: %s)" % (allpass, eta, ETA_PRINTED, eta >= ETA_PRINTED))
    out("  without the window bound (R2-D) fails in %d directions (k = %s); smallest %r" % (
        len(fails), fails, min(n["R2_min"] for n in NOW)))
    th = THETA_I
    q = Fr(5, 9) + 2 * EPS0
    led = {"theta_I - q_plus": th - q, "3 theta_I - 2.02": 3 * th - Fr(202, 100), "2 theta_I - 3/2": 2 * th - Fr(3, 2),
           "5.5 theta_I - 4.03": Fr(11, 2) * th - Fr(403, 100), "2 theta_I - 13/25": 2 * th - RATE,
           "theta_I/2 - 0.01": th / 2 - Fr(1, 100)}
    out("  exponents (exact): " + "; ".join("%s = %s" % (a, b) for a, b in led.items()))
    out("Part 4: the criterion")
    out("  outer polygon: %d vertices, all inside the 64 half-planes: %s; R = %s; max eps_k = %.2e" % (
        P4["verts"], P4["vertices_inside"], P4["R"], float(P4["eps_max"])))
    out("  D_2, D_3, D_4 (heads, up) = %s, %s, %s; tail = %s" % (
        dhi(P4["heads"][2]), dhi(P4["heads"][3]), dhi(P4["heads"][4]), dhi(P4["tail"])))
    out("  G_1..G_4 (up) = %s; gamma_2..gamma_5 (up) = %s" % (
        [dhi(P4["G"][l]) for l in (1, 2, 3, 4)], [dhi(P4["gamma"][K]) for K in (2, 3, 4, 5)]))
    out("  c = %s, q = %s; p(1) = %s; signs c2, c3, c4 <= 0 < c5: %s" % (
        [str(c) for c in CERT_C], CERT_Q, P4["P1"], P4["signs"]))
    out("  q|u|^2 >= |p(u)| on D'': %s (%d Bernstein pieces); at 0.999 q it fails (edge %s): %s" % (
        P4["edge_check"], P4["pieces"], P4["fail_edge"], P4["fails_at_0.999q"]))
    for n, v in P4["V"].items():
        out("  V(C1 = %s) <= %s ; 1 - V >= %s" % (n, dhi(v, 9), dhi(1 - v - Fr(1, 10 ** 9), 9)))
    out("  V(C1 = 6.749476) = %s" % P4["V"]["6.749476"])
    out("  largest C1 with V < 1: %s" % ("%.9f" % float(down(P4["C1_max"], 10 ** 9))))
    ok = (allpass and eta >= ETA_PRINTED and sigma > 0 and P4["vertices_inside"] and P4["edge_check"] and
          P4["signs"] and P4["P1"] == 1 and P4["V"]["6.749476"] < 1)
    out("certificate %s" % ("VALID" if ok else "FAILED"))
    return ok, eta, fails


def to_json(SUP, CHK, NOW, sigma, Mup, rng, P4, ok, eta, fails, rates=None, hr=None, KAP=None):
    res = {"model": "F1'", "rate": "13/25", "directions": NDIR, "tilts": TILTS, "base_tilts": TS1,
           "cell_width": STEP, "v0": VLO, "q_plus": QHI, "valid": ok, "smallest_margin": eta, "sigma": str(sigma),
           "without_window_fails": fails,
           "dirs": [{"k": k, "phi": "%d/64" % k, "c": str(SUP[k][0]), "gamma_minus_rate": str(SUP[k][1] - RATE),
                     "M": Mup[k], "M_hex": float(Mup[k]).hex(), "range_FK": None if rng is None else float(rng[k]),
                     "A": CHK[k]["A"], "R1_min": CHK[k]["R1_min"], "R1_cell": CHK[k]["R1_cell"],
                     "R2_min": CHK[k]["R2_min"], "R2_cell": CHK[k]["R2_cell"],
                     "R2_without_window": NOW[k]["R2_min"],
                     "r": None if rates is None else {repr(t): rates[k][t] for t in TILTS},
                     "kappa": None if KAP is None else {repr(t): KAP[k][t] for t in TILTS}} for k in range(NDIR)],
           "H_max": hr,
           "criterion": {"c": [str(c) for c in CERT_C], "q": str(CERT_Q), "R": str(P4["R"]),
                         "heads": {str(l): str(P4["heads"][l]) for l in P4["heads"]}, "tail": str(P4["tail"]),
                         "G_up": {str(l): dhi(P4["G"][l], 9) for l in P4["G"]},
                         "gamma_up": {str(K): dhi(P4["gamma"][K], 9) for K in P4["gamma"]},
                         "edge_check": P4["edge_check"], "pieces": P4["pieces"],
                         "V": {n: str(v) for n, v in P4["V"].items()},
                         "V_up9": {n: dhi(v, 9) for n, v in P4["V"].items()},
                         "C1_max": str(down(P4["C1_max"], 10 ** 9))}}
    return res


def compute():
    t0 = time.time()
    l2lo, l2hi, l2lo_q, l2hi_q = ec.ln2_doubles()
    plo, _ = ec.pi_enclosure()
    ok_enc = Fr(ec.PI_LO) < plo and Fr(l2lo) <= l2lo_q and Fr(l2hi) >= l2hi_q
    out("k5_certificate.py: Section 15 under (F1')")
    out("pi_lo < pi and ln2_lo <= log 2 <= ln2_hi: %s; %d directions x %d tilts" % (ok_enc, NDIR, len(TILTS)))
    if not ok_enc:
        out("enclosure check FAILED")
        return 1
    kappa_r(np.ones((1, G + 1)), np.zeros(1, np.int64), np.zeros(1, np.int64), G, 2)      # compile outside the guard
    value_iteration(np.zeros((1, 1 << ELL)), 2, 2)
    conv_orbit(np.zeros(3, np.int64), np.array([1, 2], np.int64), 3)
    with ec.LibmGuard():
        sq = ec.sin2_lower()
        GU = np.stack([ec.g_upper(t, sq) for t in TILTS])
        tidx = np.array([i for k in range(NDIR) for i in range(len(TILTS))], np.int64)
        shifts = np.array([k * SH for k in range(NDIR) for _ in TILTS], np.int64)
        rr, hrat, hmn = kappa_r(GU, tidx, shifts, G, ITERS)
        assert float(hmn.min()) > 0.0
        rr = np.nextafter(rr * (1.0 + F49), np.inf)
        Wc = cylinder_weights(sq)
        lam, rng = value_iteration(Wc, KDP, KDP)
        Mup = [float(x) for x in np.nextafter(lam + 1e-9, np.inf)]
    out("parts 1 and 2 (%d rates, %d value iterations) under the guard: %.1f s; max H = %.4g" % (
        rr.size, NDIR, time.time() - t0, float(hrat.max())))
    rates = [{t: float(rr[k * len(TILTS) + i]) for i, t in enumerate(TILTS)} for k in range(NDIR)]
    KAP = [{t: ec.kappa_from_r(rates[k][t]) for t in TILTS} for k in range(NDIR)]
    SUP, CHK, NOW, sigma = part3(KAP, Mup, l2lo, l2hi)
    P4 = part4([SUP[k][0] for k in range(NDIR)], Fr(l2hi))
    ok, eta, fails = report(SUP, CHK, NOW, sigma, Mup, P4)
    out("total %.1f s" % (time.time() - t0))
    res = to_json(SUP, CHK, NOW, sigma, Mup, rng, P4, ok, eta, fails, rates, float(hrat.max()), KAP)
    os.makedirs(OUTDIR, exist_ok=True)
    with open(os.path.join(OUTDIR, "k5_certificate.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, separators=(",", ":"))
    with open(os.path.join(OUTDIR, "k5_certificate.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(LINES) + "\n")
    return 0 if ok else 1


def verify():
    with open(os.path.join(OUTDIR, "k5_certificate.json"), encoding="utf-8") as f:
        st = json.load(f)
    l2lo, l2hi, l2lo_q, _ = ec.ln2_doubles()
    mp.iv.dps = 60
    KAP, Mup, okk = [], [], True
    for d in st["dirs"]:
        kd = {float(t): v for t, v in d["kappa"].items()}
        rd = {float(t): v for t, v in d["r"].items()}
        okk = okk and all(mp.mpf(kd[t]) <= (-mp.iv.log(mp.iv.mpf(rd[t])) / mp.iv.log(2)).a for t in TILTS)
        KAP.append(kd)
        Mup.append(d["M"])
    out("verify: kappa <= -log2 r at all %d stored rates: %s" % (NDIR * len(TILTS), okk))
    SUP, CHK, NOW, sigma = part3(KAP, Mup, l2lo, l2hi)
    P4 = part4([SUP[k][0] for k in range(NDIR)], Fr(l2hi))
    ok, eta, fails = report(SUP, CHK, NOW, sigma, Mup, P4)
    same = (all(str(SUP[k][0]) == st["dirs"][k]["c"] and CHK[k]["R1_min"] == st["dirs"][k]["R1_min"] and
                CHK[k]["R2_min"] == st["dirs"][k]["R2_min"] for k in range(NDIR)) and
            str(P4["V"]["6.749476"]) == st["criterion"]["V"]["6.749476"])
    good = ok and okk and same
    out("stored supports, margins and V reproduced: %s" % same)
    out("verify %s" % ("VALID" if good else "FAILED"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(verify() if "--verify" in sys.argv else compute())

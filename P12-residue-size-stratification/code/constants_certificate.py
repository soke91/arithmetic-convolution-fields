"""constants_certificate.py - the constants of Section 11 (Lemma 11.3, Proposition 11.4, Theorem 11.5) of
"Residue-size stratification of upper-bound sieve constants".

Part I (Lemma 11.3, large deviations of G_L(alpha) = sum_{1<=nu<=L} e(2^nu alpha)).
  For a direction c in [0, 1/2] put phi_c(y) = cos 2 pi (y - c) and (T_t g)(x) = 1/2 [e^{t phi_c(x/2)} g(x/2) +
  e^{t phi_c((x+1)/2)} g((x+1)/2)].  For each of the M = 512 directions c_j = j/M (j <= 256; the others follow
  from G(-alpha) = conj G(alpha)) the tilt t_j is chosen by golden section on [0.3, 4] (grid 2^12), a piecewise
  linear h on 2^17 cells is built by power iteration, and T_t h <= rho h is checked cell by cell: each preimage
  half-cell lies inside one cell of h, the weight e^{t phi_c} is maximised exactly over the half-cell, and every
  operation carries a relative pad 1e-14 (1e-12 on rho).  Then
      meas{Re(e(-c_j) G_L) >= lambda_j L} <= K_j e^{-kappa L},  lambda_j = (log rho_j + kappa)/t_j,
  K_j = max h / min h, kappa = 0.6 log 2 + 1e-6, and c_1 = max_j lambda_j / cos(pi/M), rounded up to 1e-6.
  Controls: rho_cert >= the power-iteration estimate (within 1e-3); at L = 14, c = 0, lambda = 0.7 the measure
  counted on 2^24 dyadic midpoints is below the bound; and the threshold at the exact rate 0.6 log 2, c = 0, is
  reported against the constant 0.7894009 of Pintz and Ruzsa.

Part II (Proposition 11.4).  R_0 = sum_{k odd squarefree} f(k)/eps(k), f(k) = prod_{p|k} 1/(p-2), eps(k) the order
  of 2 mod k; C_0 = prod_{p>2} (1 - (p-1)^{-2}).  B = 2^26, E = 2^16, T_max = 2^22.
  Head: k = s l with s the B-smooth part; sum_s f(s)/eps(s) over eps(s) <= E is sum_e W_B(e)/e with W_B obtained by
  Moebius inversion of P(e) = prod_{p<=B, eps(p)|e} (1 + f(p)).  Tail of the head: (P_B - V_B(E))/(E+1).  The part
  l > 1 by Abel summation in T = eps(l) with sum_{l>1, eps(l)<=T} f(l) <= prod_{p>B, eps(p)<=T}(1 + f(p)) - 1,
  bounded through the count of primes dividing prod_{e<=T}(2^e - 1) and Chebyshev's theta(x) <= x log 4; the
  range T > T_max in closed form.  An independent direct summation D(K) = sum_{k<=K} f(k)/eps(k) with
  eps(k) = lcm_{p|k} eps(p) (smallest-prime-factor table, no order classes, no Moebius inversion) gives lower
  bounds; D(10^7) must lie below the upper end.

Part III (Theorem 11.5).  A(k) = sum_{e>1} phi(e)^{-2} sum*_{r mod e} |gamma_e(r)|^{2k}.  For every odd squarefree
  m <= M0 = 131072 the counts N_{m,k}(x) = #{(s_1..s_k) in <2>^k : s_1 + ... + s_k = x mod m} are computed exactly
  in integers by convolution over the orbits of x -> 2x; P_m(k) = sum_x N_{m,k}(x)^2 / eps(m)^{2k}.  Then
  sum*_{r mod e} |gamma_e(r)|^{2k} = sum_{d|e} mu(e/d) d P_d(k), and with A_H(k) the sum over 1 < e <= M0:
      A_H(k) <= A(k) <= A_H(k) + C_0 R_0 - 1 - A_H(1)   (|gamma| <= 1 and A(1) = C_0 R_0 - 1).
  Also the bound A(k) <= C_0 (D_k(M0) + R_0 - T(M0)) - 1 with D_k(M0) = sum_{m<=M0} f(m) P_m(k) and
  T(M0) = sum_{m<=M0} f(m)/eps(m).  Controls: exact mass identities sum_x N = eps^k and sum_x N_1^2 = eps;
  eps P(1) = 1; P(k+1) <= P(k); the heads at 60000 agree with a direct trigonometric evaluation; T(10^5) equals
  the direct sum D(10^5) of Part II.

Arithmetic: model (F1), (F2), (F4) of Section 10.2 for Parts II and III, and (F1), (F2), (F') for Part I.  Pads:
  relative 1e-12 on the products, sums and the functions of (F2); 1e-9 absolute on the Moebius-inverted head
  (Proposition 11.4 bounds its error by 6e-8 against computed ends at least 3.2e-7 inside the printed ones);
  relative 1e-10 on P_m(k); sums of positive terms by math.fsum (correctly rounded).  Exact rationals downstream.

Usage (from the directory code/):  python constants_certificate.py      # about 2 minutes on 4 threads
Requirements: Python 3.8+, numpy, numba.  Output: ../results/constants_certificate.{json,txt}.
"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "4")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import numba
from numba import njit, prange

HERE = os.path.dirname(os.path.abspath(__file__))
RESDIR = os.path.join(os.path.dirname(HERE), "results")
OUTBASE = os.path.join(RESDIR, "constants_certificate")

B = 1 << 26
E = 1 << 16
TMAX = 1 << 22
M_DIR = 512
N_CERT = 1 << 17
N_SEARCH = 1 << 12
DELTA = 1e-6
LOG2 = math.log(2.0)
KAPPA = 0.6 * LOG2 + DELTA
KD = 10 ** 7
M0 = 131072
EH2 = 60000
KMAX = 4
PDELTA = 1e-10

# the numbers printed in Section 11
PRINTED = dict(c1="0.789439", lam0="0.7894233", sumK=6.32e3, lam_exact="0.78940084",
               R0=("1.936664", "1.937329"), C0=("0.660161796690", "0.660161816366"), C0_cap="0.6601618164",
               head="1.9366643248", tailA=1.882e-4, partB_head=4.563e-4, partB_tail=1.954e-5,
               ends=("1.9366643238", "1.9373283004"), n_small=40161, PB=24.32,
               D=("1.9205786", "1.9326970", "1.9356721", "1.9364218", "1.9366119"),
               A3=("0.012697", "0.013501"), A4=("0.003091", "0.003895"))

LINES = []
RES = {}


def out(s=""):
    print(s, flush=True)
    LINES.append(s)


# ============================================================ sieves
@njit(cache=True)
def spf_sieve(n):
    """smallest prime factor of 0..n (linear sieve) and the primes <= n"""
    spf = np.zeros(n + 1, np.int32)
    cap = int(1.3 * n / math.log(n)) + 1000
    pr = np.empty(cap, np.int64)
    k = 0
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i] = i
            pr[k] = i
            k += 1
        si = spf[i]
        for j in range(k):
            p = pr[j]
            if p > si or i * p > n:
                break
            spf[i * p] = p
    return spf, pr[:k]


@njit(cache=True)
def mobius(n, spf):
    mu = np.zeros(n + 1, np.int64)
    mu[1] = 1
    for i in range(2, n + 1):
        p = spf[i]
        j = i // p
        if j % p == 0:
            mu[i] = 0
        else:
            mu[i] = -mu[j]
    return mu


# ============================================================ orders of 2
@njit(cache=True)
def powmod(b, e, m):
    r = 1
    b %= m
    while e > 0:
        if e & 1:
            r = (r * b) % m
        b = (b * b) % m
        e >>= 1
    return r


@njit(parallel=True, cache=True)
def prime_orders(primes, small):
    n = primes.size
    o_out = np.zeros(n, np.int64)
    for i in prange(n):
        p = primes[i]
        if p == 2:
            continue
        o = p - 1
        rem = p - 1
        for jj in range(small.size):
            q = small[jj]
            if q * q > rem:
                break
            if rem % q == 0:
                while rem % q == 0:
                    rem //= q
                while o % q == 0 and powmod(2, o // q, p) == 1:
                    o //= q
        if rem > 1:
            q = rem
            while o % q == 0 and powmod(2, o // q, p) == 1:
                o //= q
        o_out[i] = o
    return o_out


@njit(cache=True)
def accumulate_logP(ps, os_, Emax):
    lp = np.zeros(Emax + 1)
    for i in range(ps.size):
        o = os_[i]
        w = math.log1p(1.0 / (ps[i] - 2.0))
        for e in range(o, Emax + 1, o):
            lp[e] += w
    return lp


@njit(cache=True)
def mobius_invert(P, mu, Emax):
    W = np.zeros(Emax + 1)
    for d in range(1, Emax + 1):
        pd = P[d]
        for m in range(1, Emax // d + 1):
            if mu[m] != 0:
                W[d * m] += mu[m] * pd
    return W


# ============================================================ Part II: R0 and C0
def r0_and_c0(primes, ords, mu):
    odd = primes > 2
    po = primes[odd].astype(np.float64)
    oo = ords[odd]
    lc = math.fsum(np.log1p(-1.0 / (po - 1.0) ** 2).tolist())
    C0_up = math.exp(lc) * (1 + 1e-12)
    C0_lo = math.exp(lc) * (1 - 1e-12) * math.exp(-2.0 / (B - 1))
    lpb = math.fsum(np.log1p(1.0 / (po - 2.0)).tolist())
    PB_up = math.exp(lpb) * (1 + 1e-12)
    # head: B-smooth s with eps(s) <= E
    sel = oo <= E
    ps, os_ = po[sel], oo[sel]
    lp = accumulate_logP(ps, os_, E)
    P = np.exp(lp)
    P[0] = 0.0
    W = mobius_invert(P, mu, E)
    Wmin = float(W[1:].min())
    e_idx = np.arange(1, E + 1, dtype=np.float64)
    headA = math.fsum((W[1:] / e_idx).tolist())
    padW = 1e-9
    headA_lo = headA - padW
    headA_up = headA + padW
    V = np.cumsum(W[1:])            # V[T-1] = sum_{f<=T} W(f)
    VE_lo = float(V[-1]) * (1 - 1e-12) - padW
    tailA_up = (PB_up - VE_lo) / (E + 1)
    partA_up = headA_up + tailA_up
    # F_B^up(T) = V(T)/T + sum_{T<f<=E} W(f)/f + tail  (T <= E);  P_B/T (T > E)
    Wf = W[1:] / e_idx
    rev = np.cumsum(Wf[::-1])[::-1]          # rev[T-1] = sum_{f>=T} W(f)/f
    after = np.concatenate([rev[1:], [0.0]])  # sum_{f>T}
    F = np.empty(TMAX + 2)
    F[0] = np.inf
    Tlo = np.arange(1, E + 1, dtype=np.float64)
    F[1:E + 1] = (V / Tlo + after + tailA_up) * (1 + 1e-12) + padW
    Thi = np.arange(E + 1, TMAX + 2, dtype=np.float64)
    F[E + 1:] = PB_up / Thi
    G = np.maximum.accumulate(F[::-1])[::-1]    # non-increasing envelope (an upper bound)
    # U(T) >= sum_{l>1, eps(l)<=T} f(l): primes > B with eps(p) <= T
    T = np.arange(0, TMAX + 1, dtype=np.float64)
    log2B1 = math.log2(B + 1.0)
    b1 = np.expm1(T * (T + 1) / 2.0 / log2B1 * math.log1p(1.0 / (B - 1)))
    c1c = (1 + 2.0 / (B - 1)) * math.log(4.0) / math.log(B)
    y = T * T
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = c1c * (1 + np.log(np.maximum(y, 1.0) / B)) + \
            (T * (T + 1) / (2 * np.log2(np.maximum(y, 2.0)))) * np.log1p(1.0 / np.maximum(y - 1, 1.0))
    b2 = np.where(y > B, np.expm1(lg), np.inf)
    U = np.minimum(b1, b2) * (1 + 1e-12)
    T_low = int(math.ceil(math.log2(B + 2.0)))
    U[:T_low] = 0.0
    dG = G[1:TMAX + 1] - G[2:TMAX + 2]          # G(T) - G(T+1), T = 1..TMAX
    partB_head = math.fsum((U[1:] * dG).tolist()) * (1 + 1e-12)
    beta = 2 * c1c
    kap2 = (1.0 / (4 * math.log2(TMAX))) * (TMAX / (TMAX - 1.0))
    Aconst = math.exp(c1c * (1 - math.log(B)) + kap2)
    partB_tail = Aconst * PB_up * TMAX ** (beta - 1) / (1 - beta) * (1 + 1e-12)
    partB_up = partB_head + partB_tail
    R0_up = (partA_up + partB_up) * (1 + 1e-12)
    R0_lo = headA_lo
    return dict(C0_up=C0_up, C0_lo=C0_lo, PB_up=PB_up, headA=headA, tailA_up=tailA_up,
                partB_head=partB_head, partB_tail=partB_tail, R0_up=R0_up, R0_lo=R0_lo, Wmin=Wmin,
                n_small_order=int(sel.sum()), VE=float(V[-1]), beta=beta)


@njit(cache=True)
def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


@njit(cache=True)
def _block(K, spf, op, b, nb):
    s = 0.0
    for k in range(1 + 2 * b, K + 1, 2 * nb):
        m = k
        g = 1.0
        o = 1
        ok = True
        while m > 1:
            p = spf[m]
            m //= p
            if m % p == 0:
                ok = False
                break
            g /= (p - 2.0)
            q = op[p]
            o = o // _gcd(o, q) * q
        if ok:
            s += g / o
    return s


@njit(parallel=True, cache=True)
def direct_sum(K, spf, op):
    nb = 256
    acc = np.zeros(nb)
    for b in prange(nb):
        acc[b] = _block(K, spf, op, b, nb)
    return acc


# ============================================================ Part I: the large-deviation certificate
@njit(cache=True)
def _hv(h, m, n):
    """value of the piecewise-linear h at m/(2n), m in [0, 2n]"""
    if m & 1 == 0:
        return h[(m >> 1) % n]
    j = m >> 1
    return 0.5 * (h[j % n] + h[(j + 1) % n])


@njit(cache=True)
def _weights(t, c, n):
    w0 = np.empty(n)
    w1 = np.empty(n)
    tp = 2.0 * math.pi
    for i in range(n):
        w0[i] = math.exp(t * math.cos(tp * (i / (2.0 * n) - c)))
        w1[i] = math.exp(t * math.cos(tp * ((i + n) / (2.0 * n) - c)))
    return w0, w1


@njit(cache=True)
def power_rho(t, c, n, iters):
    w0, w1 = _weights(t, c, n)
    h = np.ones(n)
    g = np.empty(n)
    r = 1.0
    for _ in range(iters):
        mx = 0.0
        for i in range(n):
            v = 0.5 * (w0[i] * _hv(h, i, n) + w1[i] * _hv(h, i + n, n))
            g[i] = v
            if v > mx:
                mx = v
        hm = 0.0
        for i in range(n):
            if h[i] > hm:
                hm = h[i]
        r = mx / hm
        for i in range(n):
            h[i] = g[i] / mx
    return r, h


@njit(cache=True)
def _umax(a, b, c):
    tp = 2.0 * math.pi
    u = max(math.cos(tp * (a - c)), math.cos(tp * (b - c)))
    for k in (-1.0, 0.0, 1.0):
        if a <= c + k <= b:
            u = 1.0
    return u + 1e-14


@njit(cache=True)
def certify(t, c, h, n):
    """rho with T_t h <= rho h on [0,1), K = max h / min h, and min h"""
    rmax = 0.0
    hmn = 1e300
    hmx = 0.0
    for i in range(n):
        if h[i] < hmn:
            hmn = h[i]
        if h[i] > hmx:
            hmx = h[i]
    for i in range(n):
        a0 = i / (2.0 * n)
        b0 = (i + 1) / (2.0 * n)
        a1 = (i + n) / (2.0 * n)
        b1 = (i + n + 1) / (2.0 * n)
        h0 = max(_hv(h, i, n), _hv(h, i + 1, n)) * (1 + 1e-14)
        h1 = max(_hv(h, i + n, n), _hv(h, i + n + 1, n)) * (1 + 1e-14)
        w0 = math.exp(t * _umax(a0, b0, c)) * (1 + 1e-14)
        w1 = math.exp(t * _umax(a1, b1, c)) * (1 + 1e-14)
        ub = 0.5 * (w0 * h0 + w1 * h1) * (1 + 1e-14)
        lo = min(h[i], h[(i + 1) % n])
        r = ub / lo * (1 + 1e-14)
        if r > rmax:
            rmax = r
    return rmax * (1 + 1e-12), hmx / hmn, hmn


@njit(cache=True)
def golden_t(c, n, iters, kappa):
    lo, hi = 0.3, 4.0
    gr = (math.sqrt(5.0) - 1) / 2
    x1 = hi - gr * (hi - lo)
    x2 = lo + gr * (hi - lo)
    f1 = (math.log(power_rho(x1, c, n, iters)[0]) + kappa) / x1
    f2 = (math.log(power_rho(x2, c, n, iters)[0]) + kappa) / x2
    for _ in range(36):
        if f1 < f2:
            hi = x2
            x2 = x1
            f2 = f1
            x1 = hi - gr * (hi - lo)
            f1 = (math.log(power_rho(x1, c, n, iters)[0]) + kappa) / x1
        else:
            lo = x1
            x1 = x2
            f1 = f2
            x2 = lo + gr * (hi - lo)
            f2 = (math.log(power_rho(x2, c, n, iters)[0]) + kappa) / x2
    return 0.5 * (lo + hi), min(f1, f2)


@njit(parallel=True, cache=True)
def ld_all(cs, kappa, n_search, n_cert):
    m = cs.size
    t_out = np.zeros(m)
    lam_float = np.zeros(m)
    rho_est = np.zeros(m)
    rho_cert = np.zeros(m)
    K = np.zeros(m)
    hmin = np.zeros(m)
    for j in prange(m):
        t, _ = golden_t(cs[j], n_search, 60, kappa)
        r, h = power_rho(t, cs[j], n_cert, 120)
        rc, k, hm = certify(t, cs[j], h, n_cert)
        t_out[j] = t
        rho_est[j] = r
        rho_cert[j] = rc
        K[j] = k
        hmin[j] = hm
        lam_float[j] = (math.log(r) + kappa) / t
    return t_out, lam_float, rho_est, rho_cert, K, hmin


@njit(parallel=True, cache=True)
def small_L_measure(L, lam, npts):
    cnt = 0
    for i in prange(npts):
        x = (i + 0.5) / npts
        s = 0.0
        for _ in range(L):
            x = 2.0 * x
            x = x - math.floor(x)
            s += math.cos(2.0 * math.pi * x)
        if s >= lam * L:
            cnt += 1
    return cnt


# ============================================================ Part III: A(k)
@njit(parallel=True, cache=True, nogil=True)
def modulus_kernel(mlist, order, kmax):
    """per odd squarefree m: eps(m), f(m), P_m(k) (k = 0..kmax) and the exact mass checks"""
    n = mlist.size
    R = np.zeros(n, np.int64)
    G = np.zeros(n)
    P = np.zeros((n, kmax + 1))
    OK = np.ones(n, np.uint8)
    for j in prange(n):
        idx = order[j]
        m = mlist[idx]
        if m == 1:
            R[idx] = 1
            G[idx] = 1.0
            for k in range(kmax + 1):
                P[idx, k] = 1.0
            continue
        g = 1.0
        rem = m
        q = 3
        while q * q <= rem:
            if rem % q == 0:
                g /= (q - 2)
                rem //= q
            q += 2
        if rem > 1:
            g /= (rem - 2)
        G[idx] = g
        # orbits of x -> 2x on Z/m
        oid = np.full(m, -1, np.int32)
        reps = np.empty(m, np.int64)
        sizes = np.empty(m, np.int64)
        no = 0
        for x in range(m):
            if oid[x] < 0:
                y = x
                s = 0
                while True:
                    oid[y] = no
                    s += 1
                    y = (2 * y) % m
                    if y == x:
                        break
                reps[no] = x
                sizes[no] = s
                no += 1
        r = sizes[oid[1]]
        R[idx] = r
        H = np.empty(r, np.int64)
        y = 1
        for t in range(r):
            H[t] = y
            y = (2 * y) % m
        Nc = np.zeros(no, np.int64)
        Nn = np.zeros(no, np.int64)
        Nc[oid[1]] = 1
        rf = float(r)
        for k in range(1, kmax + 1):
            if k > 1:
                for o in range(no):
                    x = reps[o]
                    acc = 0
                    for t in range(r):
                        z = x - H[t]
                        if z < 0:
                            z += m
                        acc += Nc[oid[z]]
                    Nn[o] = acc
                for o in range(no):
                    Nc[o] = Nn[o]
            tot = np.uint64(0)
            for o in range(no):
                tot += np.uint64(sizes[o]) * np.uint64(Nc[o])
            rk = np.uint64(1)
            for _ in range(k):
                rk *= np.uint64(r)
            if tot != rk:
                OK[idx] = 0
            if k == 1:
                sq = 0
                for o in range(no):
                    sq += sizes[o] * Nc[o] * Nc[o]
                if sq != r:
                    OK[idx] = 0
            rkf = 1.0
            for _ in range(k):
                rkf *= rf
            acc_f = 0.0
            for o in range(no):
                v = Nc[o] / rkf
                acc_f += sizes[o] * (v * v)
            P[idx, k] = acc_f
        P[idx, 0] = 1.0
    return R, G, P, OK


@njit(parallel=True, cache=True)
def eform_kernel(elist, pos, P, kmax):
    """sum_{d|e} mu(e/d) d P_d(k), with the pad base sum_{d|e} d P_d(k); phi(e)"""
    n = elist.size
    V = np.zeros((n, kmax + 1))
    W = np.zeros((n, kmax + 1))
    PHI = np.zeros(n)
    for i in prange(n):
        e = elist[i]
        fac = np.zeros(16, np.int64)
        nf = 0
        rem = e
        q = 3
        while q * q <= rem:
            if rem % q == 0:
                fac[nf] = q
                nf += 1
                rem //= q
            q += 2
        if rem > 1:
            fac[nf] = rem
            nf += 1
        ph = 1
        for f in range(nf):
            ph *= fac[f] - 1
        PHI[i] = ph
        for sub in range(1 << nf):
            d = 1
            cnt = 0
            for f in range(nf):
                if (sub >> f) & 1:
                    d *= fac[f]
                else:
                    cnt += 1
            sgn = -1.0 if (cnt & 1) else 1.0
            pd = pos[d]
            for k in range(1, kmax + 1):
                t = d * P[pd, k]
                V[i, k] += sgn * t
                W[i, k] += t
    return V, W, PHI


@njit(parallel=True, cache=True)
def trig_head(elist, kmax):
    """sum*_{r mod e} |gamma_e(r)|^{2k} by direct trigonometric sums over orbit representatives (a second path)"""
    ne = elist.size
    outv = np.zeros((ne, kmax + 1))
    for idx in prange(ne):
        e = elist[idx]
        o = 1
        x = 2 % e
        while x != 1:
            x = (2 * x) % e
            o += 1
        pw = np.empty(o, np.int64)
        x = 1
        for nu in range(o):
            pw[nu] = x
            x = (2 * x) % e
        fac = np.zeros(16, np.int64)
        nf = 0
        rem = e
        q = 3
        while q * q <= rem:
            if rem % q == 0:
                fac[nf] = q
                nf += 1
                rem //= q
            q += 2
        if rem > 1:
            fac[nf] = rem
            nf += 1
        seen = np.zeros(e, np.uint8)
        for r in range(1, e):
            if seen[r]:
                continue
            cop = True
            for f in range(nf):
                if r % fac[f] == 0:
                    cop = False
                    break
            if not cop:
                continue
            re_ = 0.0
            im_ = 0.0
            for nu in range(o):
                v = (r * pw[nu]) % e
                seen[v] = 1
                ang = 2.0 * math.pi * v / e
                re_ += math.cos(ang)
                im_ += math.sin(ang)
            g2 = (re_ * re_ + im_ * im_) / (o * o)
            p = 1.0
            for k in range(1, kmax + 1):
                p *= g2
                outv[idx, k] += o * p
    return outv


# ============================================================ helpers
def fr_up(x, d):
    return Fr(math.ceil(Fr(x) * 10 ** d), 10 ** d)


def fr_dn(x, d):
    return Fr(math.floor(Fr(x) * 10 ** d), 10 ** d)


def s_(q, d):
    n = int(q * 10 ** d)
    return "%d.%0*d" % (n // 10 ** d, d, n % 10 ** d)


def fsum_up(a):
    return math.fsum((np.asarray(a, np.float64) * (1.0 + 1e-14)).tolist()) * (1.0 + 1e-15)


def fsum_lo(a):
    return math.fsum((np.asarray(a, np.float64) * (1.0 - 1e-14)).tolist()) * (1.0 - 1e-15)


def check(name, ok):
    RES.setdefault("checks", {})[name] = bool(ok)
    if not ok:
        out("CHECK FAILED: %s" % name)
    return ok


# ============================================================ main
def main():
    t0 = time.time()
    out("constants_certificate.py: Section 11 (Lemma 11.3, Proposition 11.4, Theorem 11.5); numba threads %d"
        % numba.get_num_threads())
    out("B = 2^26, E = 2^16, T_max = 2^22; M = %d directions, h on 2^17 cells, search grid 2^12; kappa = 0.6 log 2"
        " + %g; M0 = %d" % (M_DIR, DELTA, M0))
    spf, primes = spf_sieve(B)
    small = primes[primes <= 8200]
    ords = prime_orders(primes, small)
    bad = 0
    for p, o in zip(primes[1:2001].tolist(), ords[1:2001].tolist()):
        x, k = 2 % p, 1
        while x != 1:
            x = 2 * x % p
            k += 1
        bad += (k != o)
    out("primes <= B: %d; orders of 2 computed; direct check on the first 2000 odd primes: %d mismatches (%.1f s)"
        % (primes.size, bad, time.time() - t0))
    check("orders", bad == 0)

    # ---------------- Part II
    mu = mobius(E, spf)
    rc = r0_and_c0(primes, ords, mu)
    out("")
    out("[Proposition 11.4] head (B-smooth, eps <= E) = %.10f; tail of the head <= %.4e; l > 1: T <= T_max <= %.4e,"
        " T > T_max <= %.4e" % (rc["headA"], rc["tailA_up"], rc["partB_head"], rc["partB_tail"]))
    out("   primes p <= B with eps(p) <= E: %d; P_B <= %.6f; min W_B = %.2e; beta = %.4f" % (
        rc["n_small_order"], rc["PB_up"], rc["Wmin"], rc["beta"]))
    out("   R0 in [%.13f, %.13f]  (ends rounded out at 10 digits: %s, %s)" % (
        rc["R0_lo"], rc["R0_up"], s_(fr_dn(rc["R0_lo"], 10), 10), s_(fr_up(rc["R0_up"], 10), 10)))
    out("   C0 in [%.15f, %.15f]" % (rc["C0_lo"], rc["C0_up"]))
    R0_UP, R0_LO = fr_up(rc["R0_up"], 6), fr_dn(rc["R0_lo"], 6)
    C0_UP, C0_LO = fr_up(rc["C0_up"], 10), fr_dn(rc["C0_lo"], 10)
    out("   rounded: R0 in [%s, %s]; C0 <= %s" % (s_(R0_LO, 6), s_(R0_UP, 6), s_(C0_UP, 10)))
    pr = PRINTED
    check("R0 printed", (s_(R0_LO, 6), s_(R0_UP, 6)) == pr["R0"])
    check("C0 printed", Fr(pr["C0"][0]) <= Fr(rc["C0_lo"]) and Fr(rc["C0_up"]) <= Fr(pr["C0"][1])
          and s_(C0_UP, 10) == pr["C0_cap"])
    check("pieces printed", "%.10f" % rc["headA"] == pr["head"] and rc["tailA_up"] <= pr["tailA"]
          and rc["partB_head"] <= pr["partB_head"] and rc["partB_tail"] <= pr["partB_tail"]
          and rc["n_small_order"] == pr["n_small"] and rc["PB_up"] < pr["PB"])
    check("computed ends printed", s_(fr_dn(rc["R0_lo"], 10), 10) == pr["ends"][0]
          and s_(fr_up(rc["R0_up"], 10), 10) == pr["ends"][1])
    out("   the printed gap: the computed ends lie %.2e and %.2e inside [%s, %s]" % (
        rc["R0_lo"] - float(pr["R0"][0]), float(pr["R0"][1]) - rc["R0_up"], *pr["R0"]))
    RES["R0C0"] = rc
    # direct partial sums
    pk = primes[primes <= KD]
    op = np.zeros(KD + 1, np.int64)
    op[pk] = ords[:pk.size]
    Dd = {}
    for K in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7):
        Dd[K] = math.fsum(direct_sum(K, spf, op).tolist())
    out("   direct sums D(K), K = 10^3..10^7: %s" % ", ".join("%.10f" % v for v in Dd.values()))
    check("direct sums below the upper end and non-decreasing", Dd[KD] * (1 - 1e-12) <= rc["R0_up"] and
          all(a <= b for a, b in zip(list(Dd.values())[:-1], list(Dd.values())[1:])))
    check("direct sums printed", tuple("%.7f" % v for v in Dd.values()) == pr["D"])
    RES["D"] = {str(k): v for k, v in Dd.items()}

    # ---------------- Part I
    t1 = time.time()
    js = np.arange(0, M_DIR // 2 + 1)
    cs = js / float(M_DIR)
    t_, lamf, rho_e, rho_c, K, hmin = ld_all(cs, KAPPA, N_SEARCH, N_CERT)
    lam_cert = (np.log(rho_c) + 1e-13 + KAPPA) / t_ * (1 + 1e-12)
    jbind = int(np.argmax(lam_cert))
    cosM = math.cos(math.pi / M_DIR) * (1 - 1e-15)
    c1cert_f = float(lam_cert.max()) / cosM
    c1cert = Fr(math.ceil(c1cert_f * 1e6), 10 ** 6)
    sumK = float(K[0] + 2 * K[1:M_DIR // 2].sum() + K[M_DIR // 2])
    out("")
    out("[Lemma 11.3] (%.1f s) largest threshold lambda_j = %.8f at j = %d (c = %.6f, t = %.6f); divided by "
        "cos(pi/M): %.8f; c1 <= %s" % (time.time() - t1, lam_cert.max(), jbind, cs[jbind], t_[jbind], c1cert_f,
                                        s_(c1cert, 6)))
    for j in [0, 1, 2, 4, 8, 16, 32, 64, 128, 256]:
        out("   j=%3d c=%.5f t=%.4f rho_est=%.9f rho_cert=%.9f K=%.3f lambda=%.7f" % (
            j, cs[j], t_[j], rho_e[j], rho_c[j], K[j], lam_cert[j]))
    out("   sum of K_j over all %d directions <= %.4e" % (M_DIR, sumK))
    ok4 = bool(np.all(rho_c >= rho_e) and np.all(rho_c / rho_e - 1 <= 1e-3) and np.all(hmin > 0))
    out("   rho_cert >= rho_est, within %.3e: %s" % (float((rho_c / rho_e - 1).max()), ok4))
    check("LD certificate", ok4)
    tt, ff = golden_t(0.0, N_CERT, 120, 0.6 * LOG2)
    out("   threshold at the exact rate 0.6 log 2, c = 0: %.8f at t = %.6f (Pintz and Ruzsa: 0.7894009)" % (ff, tt))
    Ls, lam5 = 14, 0.7
    t5 = float(t_[0])
    r5, h5 = power_rho(t5, 0.0, N_CERT, 120)
    rc5, K5, _ = certify(t5, 0.0, h5, N_CERT)
    cnt = small_L_measure(Ls, lam5, 1 << 24)
    meas = cnt / float(1 << 24)
    bound = math.exp(-t5 * lam5 * Ls) * rc5 ** Ls * K5
    out("   L = 14, lambda = 0.7, c = 0: measure %.4e <= bound %.4e: %s" % (meas, bound, meas <= bound))
    check("small-L control", meas <= bound)
    check("Lemma 11.3 printed", s_(c1cert, 6) == pr["c1"] and "%.7f" % float(lam_cert.max()) == pr["lam0"]
          and jbind == 0 and sumK <= pr["sumK"] and "%.8f" % ff == pr["lam_exact"])
    RES["LD"] = dict(c1=s_(c1cert, 6), jbind=jbind, t=t_.tolist(), lam=lam_cert.tolist(), rho_cert=rho_c.tolist(),
                     rho_est=rho_e.tolist(), K=K.tolist(), sumK=sumK, exact_rate_threshold=ff, small_L=[meas, bound])

    # ---------------- Part III
    t2 = time.time()
    muM = mobius(M0, spf)
    ms = np.arange(1, M0 + 1, dtype=np.int64)
    sel = (muM[1:] != 0) & (ms % 2 == 1)
    mlist = ms[sel]
    n = mlist.size
    order = np.random.default_rng(20261115).permutation(n).astype(np.int64)     # load balance only
    R, G, P, OK = modulus_kernel(mlist, order, KMAX)
    out("")
    out("[Theorem 11.5] odd squarefree m <= %d: %d; orbit convolutions %.1f s" % (M0, n, time.time() - t2))
    c3dev = float(np.max(np.abs(R * P[:, 1] - 1.0)))
    okm = bool(OK.all()) and c3dev <= 1e-12 and bool(np.all(P[:, 2:] <= P[:, 1:-1] * (1 + 1e-12)))
    out("   exact mass identities: %d failures; max |eps P(1) - 1| = %.2e; P(k+1) <= P(k): %s" % (
        int((OK == 0).sum()), c3dev, okm))
    check("A(k) mass identities", okm)
    gl = G * (1 - 1e-14)
    T_lo = fsum_lo(gl / R)
    i1e5 = int(np.searchsorted(mlist, 100000, side="right"))
    T_1e5 = math.fsum((G[:i1e5] / R[:i1e5]).tolist())
    out("   T(M0) >= %.10f; T(10^5) = %.13f, direct sum D(10^5) = %.13f" % (T_lo, T_1e5, Dd[10 ** 5]))
    check("T(1e5) = D(1e5)", abs(T_1e5 / Dd[10 ** 5] - 1) <= 1e-12 and Fr(T_lo) <= R0_UP)
    dform = {}
    for k in range(1, KMAX + 1):
        D_up = fsum_up(G * P[:, k] * (1 + PDELTA))
        D_lo = fsum_lo(G * P[:, k] * (1 - PDELTA))
        up = C0_UP * (Fr(D_up) + R0_UP - Fr(T_lo)) - 1
        lo = C0_LO * Fr(D_lo) - 1
        dform[k] = (fr_up(up, 6), fr_dn(lo, 6))
    pos = np.zeros(M0 + 1, np.int64)
    pos[mlist] = np.arange(n)
    elist = mlist[mlist > 1]
    V, W, PHI = eform_kernel(elist, pos, P, KMAX)
    phi2 = PHI * PHI
    AH = {}
    for EH, tag in ((EH2, "60000"), (M0, "M0")):
        msk = elist <= EH
        AH[tag] = {}
        for k in range(1, KMAX + 1):
            val = V[msk, k] / phi2[msk]
            pad = PDELTA * W[msk, k] / phi2[msk]
            AH[tag][k] = (fsum_lo(np.maximum(val - pad, 0.0)), math.fsum(val.tolist()), fsum_up(val + pad))
    el2 = elist[elist <= EH2]
    th = trig_head(el2, KMAX)
    ph2 = np.array([PHI[i] for i in range(el2.size)]) ** 2
    trig = [math.fsum((th[:, k] / ph2).tolist()) for k in range(KMAX + 1)]
    devs = [abs(AH["60000"][k][1] - trig[k]) for k in range(1, KMAX + 1)]
    out("   heads at e <= 60000, convolution path against trigonometric path: max difference %.2e" % max(devs))
    check("two paths", max(devs) <= 1e-9)
    tail1 = C0_UP * R0_UP - 1 - Fr(AH["M0"][1][0])
    eform = {}
    for k in range(1, KMAX + 1):
        eform[k] = (fr_up(Fr(AH["M0"][k][2]) + tail1, 6), fr_dn(AH["M0"][k][0], 6))
    for k in range(1, KMAX + 1):
        out("   k=%d: A_H(k) = %.10f;  A(%d) in [%s, %s]  (second bound: A(%d) <= %s)" % (
            k, AH["M0"][k][1], k, s_(eform[k][1], 6), s_(eform[k][0], 6), k, s_(dform[k][0], 6)))
    out("   tail C0 R0 - 1 - A_H(1) <= %.4e" % float(tail1))
    check("Theorem 11.5 printed", (s_(eform[3][1], 6), s_(min(eform[3][0], dform[3][0]), 6)) == pr["A3"]
          and (s_(eform[4][1], 6), s_(min(eform[4][0], dform[4][0]), 6)) == pr["A4"])
    RES["Ak"] = dict(eform={k: [str(v[1]), str(v[0])] for k, v in eform.items()},
                     dform_upper={k: str(v[0]) for k, v in dform.items()},
                     AH={t: {k: list(v) for k, v in d.items()} for t, d in AH.items()}, n_moduli=int(n))
    RES["caps"] = dict(c1=s_(c1cert, 6), R0=s_(R0_UP, 6), C0=s_(C0_UP, 10), C0_lo=s_(C0_LO, 10),
                       A3=s_(min(eform[3][0], dform[3][0]), 6), A4=s_(min(eform[4][0], dform[4][0]), 6))
    valid = all(RES["checks"].values())
    RES["valid"] = valid
    out("")
    out("caps used by the paper: c1 <= %s, R0 <= %s, C0 <= %s, A(3) <= %s, A(4) <= %s" % (
        RES["caps"]["c1"], RES["caps"]["R0"], RES["caps"]["C0"], RES["caps"]["A3"], RES["caps"]["A4"]))
    out("elapsed %.1f s" % (time.time() - t0))
    out("certificate %s" % ("VALID" if valid else "NOT VALID"))
    with open(OUTBASE + ".txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(LINES) + "\n")
    with open(OUTBASE + ".json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(RES, f, indent=1, default=str)
    return 0 if valid else 2


if __name__ == "__main__":
    sys.exit(main())

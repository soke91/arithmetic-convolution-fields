"""lucas_certificate.py - the constants of Section 16 (A_LB, M_L(2,4), M_L(1,5); Lemma 16.6) of
"Residue-size stratification of upper-bound sieve constants".

Objects (Sun's notation, [Sun, (4.1)-(4.4), Section 8]).  a(d) = prod_{p|d} 1/(p-2) over odd squarefree d.  For a
sequence (Fibonacci F_n or Lucas L_n) and a class of indices, delta(d) is the exact collision density over a
complete joint period T_d = lcm(pi(d), 3), pi the Pisano period:
    same-parity constants (FQ, LQ): (|h_A|^2 + |h_B|^2)/T^2, h_A, h_B the histograms of the classes 3|n, 3 n;
    odd class (FB, LB):             |h_B|^2/(2T/3)^2.
The bound of Section 16.2 (The numbers) is
    A <= 2C0_up [S(D) + Omega(D) + B_2(D, 10^8) + TAIL],   2C0_up = 1.32034,
    S(D)      = sum_{d <= D} a(d) delta(d)                               (exact integer histograms)
    Omega(D)  = sum_{p <= D} delta(p)/(p-2) [W(p) - W_p(D/p)]             (moduli d = p e > D with P+(e) < p;
                W(p) = prod_{3<=q<p} (q-1)/(q-2), W_p(X) = sum a(e) over odd squarefree e <= X with P+(e) < p;
                delta(d) <= delta(P+(d)))
    B_2       = sum_{D < p <= 10^8} c/(pi(p)(p-2)) W(p),  c = 4 (same parity), 6 (odd class)  ([Sun, (4.6), Lemma 4.1])
    TAIL      = Sun's bound for p > 10^8: 0.00330 (same parity), 0.00494 (odd class).
pi(p) for p != 2, 5 comes from z(p) | p - (5/p) by fast doubling and [Sun, Lemma 4.1] (z odd: 4z; z even and
F_{z+1} = 1: z; F_{z+1} = -1: 2z).  The Lucas sequence has the same period, and [Sun, Lemma 4.1] bounds its
occurrences by 4 per period, so delta_LB(p) <= 6/pi(p) <= 6/z(p).
Each term of S, Omega and B_2 is rounded up to the grid 1e-15, as in Sun's outward-rounded tables, and the pad
3e-10 is added before the factor 1.32034 (Lemma 16.6).  The local constants M(a, b) follow [Sun, Section 8]:
the odd squarefree d <= 300, C0 replaced by 0.6601, the histograms of the two classes over lcm(pi(d), 3), the
minimum over target residues of their a-fold and b-fold cyclic convolution, weighted by a(d); the result is
multiplied by 1 - 1e-10.
The proof of Theorem B is then evaluated in exact rationals of the printed decimals: with omega = 1e-4,
beta_bar = 3.322740670 (Section 16.1, from profile_certificate.py), 0.61 d_B = 0.61 * 0.72218,
lambda_e^2 = 0.34987225 and lambda_o = 0.349,
    E = (beta_bar - (1 - omega)) A_LB + 0.61 d_B,  m_e = (1 - omega) M_L(2,4) - lambda_e^2 E,
    m_o = (1 - omega) M_L(1,5) - lambda_o E,
and the break-even value of the stratified mean constant for m_e (the value of 2 (beta_bar - 0.0003) at m_e = 0).

Controls against printed values (each raw value within the stated tolerance of the printed one):
  [Sun] same-parity 1.32034 (S + Omega)(10^4) for F and L; odd-class 1.32034 (S + Omega)(390000) for F; the
  brackets B_2 for c = 4 from 10^4 and c = 6 from 390000; the assembled A_F, A_L (D = 10^4) and A_B (D = 390000);
  the Fibonacci split constants M(2,4), M(1,5).  [SX, App. B.3] the complete odd-Lucas sum for d <= 10^5 and the
  bracket over 10^5 < p <= 10^8.  Also: the fast-doubling periods are consistent ((F_pi, F_{pi+1}) = (0, 1) mod
  p) and agree with the stopping periods of the histogram pass for every p <= D.

Usage (from the directory code/):  python lucas_certificate.py       # 5 to 10 minutes on 4 threads, 1.2 GB
Requirements: Python 3.8+, numpy, numba.  Output: ../results/lucas_certificate.{json,txt}.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import numba as nb

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "results", "lucas_certificate")
D, PMAX = 390000, 100_000_000
C2UP2, C2LOW, OMEGA, PAD = 1.32034, 0.6601, 1e-4, 1e-10
C0_CAP = 0.6601618164                                  # Proposition 11.4
TAIL_Q, TAIL_B = 0.00330, 0.00494                      # Sun's bounds for p > 10^8
# printed values used as controls
SUN = dict(SO_F=1.241697034908400, SO_L=1.274207656787892, SO_B=2.191813461683394, B2_4=0.001696971409610,
           B2_6=0.000107359308192, A_F=1.248294736140, A_L=1.280805358019, A_B=2.198477692073,
           M24=1.994280988385600, M15=1.994339515882465)
SX = dict(S_LB_1e5=1.691933204677, B2_1e5=0.000371798387)
PRINTED = dict(A_LB="2.258826579", M24="1.993509772739", M15="1.993495331045", n_d=158063,
               m_e="0.0034385", m_o="0.0083849", break_even="6.653583")
THM_B = dict(omega="0.0001", beta_bar="3.322740670", d_B="0.72218", lam_e2="0.34987225", lam_o="0.349",
             reserve="0.0003")
lines = []


def say(s=""):
    print(s, flush=True)
    lines.append(s)


# ---------------------------------------------------------------- sieves
@nb.njit(cache=True, nogil=True)
def spf_sieve(n):
    """smallest prime factor for 0..n (linear sieve) and the primes <= n"""
    spf = np.zeros(n + 1, np.uint32)
    cap = int(1.3 * n / math.log(n)) + 1000
    pr = np.empty(cap, np.int64); k = 0
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i] = i; pr[k] = i; k += 1
        si = np.int64(spf[i])
        for j in range(k):
            p = pr[j]
            if p > si or i * p > n:
                break
            spf[i * p] = p
    return spf, pr[:k]


@nb.njit(cache=True, nogil=True)
def odd_sqfree(Dm, spf):
    """odd squarefree d <= Dm (ascending), a(d), largest prime factor (1 for d = 1)"""
    n = 0
    ds = np.empty(Dm // 2 + 1, np.int64); ad = np.empty(Dm // 2 + 1); lp = np.empty(Dm // 2 + 1, np.int64)
    for d in range(1, Dm + 1, 2):
        t = d; a = 1.0; big = 1; ok = True
        while t > 1:
            q = np.int64(spf[t]); t //= q
            if t % q == 0:
                ok = False; break
            a /= (q - 2); big = q
        if ok:
            ds[n] = d; ad[n] = a; lp[n] = big; n += 1
    return ds[:n], ad[:n], lp[:n]


# ---------------------------------------------------------------- exact collision densities, d <= D
@nb.njit(parallel=True, cache=True, nogil=True)
def collisions(ds):
    """per d: [delta_FQ, delta_LQ, delta_FB, delta_LB] over T = lcm(pi(d), 3), and T"""
    out = np.zeros((ds.shape[0], 4)); per = np.zeros(ds.shape[0], np.int64)
    for i in nb.prange(ds.shape[0]):
        per[i] = collide_one(ds[i], out[i])
    return out, per


@nb.njit(cache=True, nogil=True)
def collide_one(d, o):
    if d == 1:
        o[0] = 5.0 / 9.0; o[1] = 5.0 / 9.0; o[2] = 1.0; o[3] = 1.0
        return 3
    hFA = np.zeros(d, np.int64); hFB = np.zeros(d, np.int64)
    hLA = np.zeros(d, np.int64); hLB = np.zeros(d, np.int64)
    f0, f1 = 0, 1
    l0, l1 = 2 % d, 1
    n = 0; c3 = 0
    while True:
        if c3 == 0:
            hFA[f0] += 1; hLA[l0] += 1
        else:
            hFB[f0] += 1; hLB[l0] += 1
        f2 = f0 + f1
        if f2 >= d: f2 -= d
        l2 = l0 + l1
        if l2 >= d: l2 -= d
        f0 = f1; f1 = f2; l0 = l1; l1 = l2
        n += 1; c3 += 1
        if c3 == 3: c3 = 0
        if c3 == 0 and f0 == 0 and f1 == 1:
            break
    T = n
    sFA = np.int64(0); sFB = np.int64(0); sLA = np.int64(0); sLB = np.int64(0)
    for r in range(d):
        sFA += hFA[r] * hFA[r]; sFB += hFB[r] * hFB[r]
        sLA += hLA[r] * hLA[r]; sLB += hLB[r] * hLB[r]
    TT = float(T) * float(T); TB = (2.0 * T / 3.0) ** 2
    o[0] = (sFA + sFB) / TT; o[1] = (sLA + sLB) / TT
    o[2] = sFB / TB; o[3] = sLB / TB
    return T


@nb.njit(parallel=True, cache=True, nogil=True)
def w_trunc(pr, Dm, ds, ad, lp):
    """W_p(Dm // p) = sum a(e) over odd squarefree e <= Dm // p with P+(e) < p"""
    out = np.zeros(pr.shape[0])
    for i in nb.prange(pr.shape[0]):
        p = pr[i]; X = Dm // p; s = 0.0
        for k in range(ds.shape[0]):
            if ds[k] > X:
                break
            if lp[k] < p:
                s += ad[k]
        out[i] = s
    return out


# ---------------------------------------------------------------- prime Pisano periods by fast doubling
@nb.njit(cache=True, nogil=True)
def fibpair(n, p):
    """(F_n mod p, F_{n+1} mod p); all products < 2^55 for p < 2^27"""
    a, b = 0, 1
    k = 0
    while (n >> k) > 1:
        k += 1
    for i in range(k, -1, -1):
        c = a * ((2 * b - a) % p) % p
        e = (a * a + b * b) % p
        if (n >> i) & 1:
            a, b = e, (c + e) % p
        else:
            a, b = c, e
    return a, b


@nb.njit(parallel=True, cache=True, nogil=True)
def prime_periods(pr, spf):
    n = pr.shape[0]
    PI = np.zeros(n, np.int64); Z = np.zeros(n, np.int64); bad = np.zeros(n, np.int8)
    for i in nb.prange(n):
        PI[i], Z[i], bad[i] = period_one(pr[i], spf)
    return PI, Z, bad


@nb.njit(cache=True, nogil=True)
def period_one(p, spf):
    """(pi(p), z(p), failure flag) for an odd prime p"""
    if p == 5:
        return 20, 5, 0
    flag = 0
    r = p % 5
    m = p - 1 if (r == 1 or r == 4) else p + 1
    z = m; t = m
    while t > 1:
        q = np.int64(spf[t])
        while t % q == 0:
            t //= q
        while z % q == 0:
            f, g = fibpair(z // q, p)
            if f == 0:
                z //= q
            else:
                break
    f, c = fibpair(z, p)
    if f != 0:
        flag = 1
    if z % 2 == 1:
        P_ = 4 * z
    elif c == 1:
        P_ = z
    elif c == p - 1:
        P_ = 2 * z
    else:
        flag = 1; P_ = 4 * z
    a, b = fibpair(P_, p)
    if not (a == 0 and b == 1):
        flag = 1
    return P_, z, flag


# ---------------------------------------------------------------- local constants, d <= 300
@nb.njit(cache=True, nogil=True)
def cconv(x, y):
    n = x.shape[0]; out = np.zeros(n)
    for i in range(n):
        if x[i] == 0.0:
            continue
        for j in range(n):
            k = i + j
            if k >= n: k -= n
            out[k] += x[i] * y[j]
    return out


@nb.njit(parallel=True, cache=True, nogil=True)
def local_mins(ds, ka, kb, lucas):
    out = np.zeros(ds.shape[0])
    for i in nb.prange(ds.shape[0]):
        out[i] = local_min_one(ds[i], ka, kb, lucas)
    return out


@nb.njit(cache=True, nogil=True)
def local_min_one(d, ka, kb, lucas):
    if d == 1:
        return 1.0
    hA = np.zeros(d); hB = np.zeros(d)
    a0 = 2 % d if lucas else 0
    a1 = 1 % d
    n = 0; c3 = 0; f0 = 0; f1 = 1 % d           # the Fibonacci state fixes the period T = lcm(pi(d), 3)
    while True:
        if c3 == 0:
            hA[a0] += 1.0
        else:
            hB[a0] += 1.0
        a2 = a0 + a1
        if a2 >= d: a2 -= d
        a0 = a1; a1 = a2
        f2 = f0 + f1
        if f2 >= d: f2 -= d
        f0 = f1; f1 = f2
        n += 1; c3 += 1
        if c3 == 3: c3 = 0
        if c3 == 0 and f0 == 0 and f1 == 1:
            break
    hA /= (n // 3); hB /= (2 * n // 3)
    r = np.zeros(d); r[0] = 1.0
    for _ in range(ka):
        r = cconv(r, hA)
    for _ in range(kb):
        r = cconv(r, hB)
    return r.min()


def fsum(x):
    return math.fsum(np.asarray(x, float).tolist())


def up15(t):
    """each term rounded up to a multiple of 1e-15"""
    return np.ceil(np.asarray(t, float) * 1e15) / 1e15


KEYS = ("FQ", "LQ", "FB", "LB")
CK = {"FQ": 4.0, "LQ": 4.0, "FB": 6.0, "LB": 6.0}


def main():
    t00 = time.time()
    say(f"lucas_certificate.py: Section 16; D = {D}, primes up to {PMAX}; numba threads {nb.config.NUMBA_NUM_THREADS}")
    t0 = time.time()
    spf, primes = spf_sieve(PMAX + 2)
    oddp = primes[primes >= 3]
    oddp = oddp[oddp <= PMAX]
    say(f"sieve: {oddp.shape[0]} odd primes <= {PMAX} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    ds, ad, lp = odd_sqfree(D, spf)
    order = np.random.default_rng(20261115).permutation(ds.shape[0])     # load balance of the static chunks only
    col = np.empty((ds.shape[0], 4)); per = np.empty(ds.shape[0], np.int64)
    c_, p_ = collisions(ds[order]); col[order] = c_; per[order] = p_
    say(f"collision densities: {ds.shape[0]} odd squarefree d <= {D} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    PI, Z, bad = prime_periods(oddp, spf)
    fac = (oddp - 1.0) / (oddp - 2.0)
    W = np.concatenate([[1.0], np.cumprod(fac)[:-1]])          # W(p) = prod_{3 <= q < p} (q-1)/(q-2)
    pD = oddp[oddp <= D]
    idx = np.searchsorted(ds, pD)
    assert np.all(ds[idx] == pD)
    lcm3 = np.where(PI[:pD.shape[0]] % 3 == 0, PI[:pD.shape[0]], 3 * PI[:pD.shape[0]])
    per_ok = bool(bad.sum() == 0 and np.all(lcm3 == per[idx]))
    say(f"prime periods: {oddp.shape[0]} primes, {int(bad.sum())} failures; lcm(pi(p), 3) = histogram period for "
        f"all {pD.shape[0]} primes p <= D: {per_ok} ({time.time() - t0:.1f} s)")

    def parts(Dc):
        m = ds <= Dc
        pc = oddp[oddp <= Dc]
        ic = np.searchsorted(ds, pc)
        wt = w_trunc(pc, Dc, ds, ad, lp)
        gap = W[:pc.shape[0]] - wt
        res = {}
        big = (oddp > Dc)
        for j, k in enumerate(KEYS):
            tS = ad[m] * col[m, j]
            tO = col[ic, j] / (pc - 2.0) * gap
            tB = CK[k] / PI[big] / (oddp[big] - 2.0) * W[big]
            res[k] = {"S": fsum(tS), "Omega": fsum(tO), "B2": fsum(tB),
                      "S_r": fsum(up15(tS)), "Omega_r": fsum(up15(tO)), "B2_r": fsum(up15(tB))}
        res["min_gap"] = float(gap.min())
        return res

    P = {}
    for Dc in (10000, 30000, 100000, 200000, D):
        P[Dc] = r = parts(Dc)
        say(f"D = {Dc:>6}: " + "  ".join(f"{k}: S={r[k]['S']:.12f} Omega={r[k]['Omega']:.12f} B2={r[k]['B2']:.15f}"
                                         for k in ("FB", "LB")))
    ctrl = {"periods": per_ok}
    r, rb = P[10000], P[D]
    qF = C2UP2 * (r["FQ"]["S_r"] + r["FQ"]["Omega_r"]); qL = C2UP2 * (r["LQ"]["S_r"] + r["LQ"]["Omega_r"])
    ctrl["Sun same parity"] = bool(abs(qF - SUN["SO_F"]) < 1e-9 and abs(qL - SUN["SO_L"]) < 1e-9)
    say(f"[Sun] 1.32034 (S + Omega)(10^4): F {qF:.15f} ({SUN['SO_F']:.15f}), L {qL:.15f} ({SUN['SO_L']:.15f})")
    qB = C2UP2 * (rb["FB"]["S_r"] + rb["FB"]["Omega_r"])
    ctrl["Sun odd class"] = bool(abs(qB - SUN["SO_B"]) < 1e-9)
    say(f"[Sun] 1.32034 (S + Omega)(390000), F odd class: {qB:.15f} ({SUN['SO_B']:.15f})")
    b4, b6 = r["FQ"]["B2_r"], rb["FB"]["B2_r"]
    ctrl["Sun brackets"] = bool(abs(b4 - SUN["B2_4"]) < 1e-10 and abs(b6 - SUN["B2_6"]) < 1e-10
                                and r["LQ"]["B2_r"] == b4 and rb["LB"]["B2_r"] == b6)
    say(f"[Sun] B_2, c = 4 from 10^4: {b4:.15f} ({SUN['B2_4']:.15f}); c = 6 from 390000: {b6:.15f} "
        f"({SUN['B2_6']:.15f})")
    aF = C2UP2 * (r["FQ"]["S_r"] + r["FQ"]["Omega_r"] + r["FQ"]["B2_r"] + TAIL_Q)
    aL = C2UP2 * (r["LQ"]["S_r"] + r["LQ"]["Omega_r"] + r["LQ"]["B2_r"] + TAIL_Q)
    aB = C2UP2 * (rb["FB"]["S_r"] + rb["FB"]["Omega_r"] + rb["FB"]["B2_r"] + TAIL_B)
    ctrl["Sun assembled"] = bool(abs(aF - SUN["A_F"]) < 1e-9 and abs(aL - SUN["A_L"]) < 1e-9
                                 and abs(aB - SUN["A_B"]) < 1e-9)
    say(f"[Sun] A_F {aF:.12f} ({SUN['A_F']:.12f}), A_L {aL:.12f} ({SUN['A_L']:.12f}), A_B {aB:.12f} "
        f"({SUN['A_B']:.12f})")
    s5, b5 = P[100000]["LB"]["S"], P[100000]["LB"]["B2"]
    ctrl["Shen-Xu"] = bool(abs(s5 - SX["S_LB_1e5"]) < 1e-11 and s5 <= SX["S_LB_1e5"]
                           and abs(b5 - SX["B2_1e5"]) < 1e-12)
    say(f"[SX] odd Lucas class, d <= 10^5: S = {s5:.13f} ({SX['S_LB_1e5']:.12f}); B_2 over (10^5, 10^8] = {b5:.14f} "
        f"({SX['B2_1e5']:.12f})")

    t0 = time.time()
    small = ds <= 300
    dsm, adm = ds[small], ad[small]

    def M(ka, kb, lucas):
        return 2 * C2LOW * fsum(adm * local_mins(dsm, ka, kb, lucas))
    MF24, MF15 = M(2, 4, False), M(1, 5, False)
    ctrl["Sun local constants"] = bool(abs(MF24 / SUN["M24"] - 1) < 1e-9 and abs(MF15 / SUN["M15"] - 1) < 1e-9)
    say(f"[Sun] Fibonacci split constants: M(2,4) = {MF24:.15f} ({SUN['M24']:.15f}), M(1,5) = {MF15:.15f} "
        f"({SUN['M15']:.15f})")
    ML24, ML15 = M(2, 4, True), M(1, 5, True)
    ML24d, ML15d = ML24 * (1 - 1e-10), ML15 * (1 - 1e-10)
    def dn12(x):
        q = math.floor(Fr(x) * 10 ** 12)
        return "%d.%012d" % (q // 10 ** 12, q % 10 ** 12)
    say(f"Lucas split constants: M_L(2,4) = {ML24:.15f} (times 1 - 1e-10, rounded down: {dn12(ML24d)}), "
        f"M_L(1,5) = {ML15:.15f} ({dn12(ML15d)}) ({time.time() - t0:.1f} s)")
    q = rb["LB"]
    A_raw = C2UP2 * (q["S"] + q["Omega"] + q["B2"] + TAIL_B)
    A_up = C2UP2 * (q["S_r"] + q["Omega_r"] + q["B2_r"] + 3 * PAD) + C2UP2 * TAIL_B
    say(f"A_LB <= 1.32034 [S {q['S_r']:.12f} + Omega {q['Omega_r']:.12f} + B_2 {q['B2_r']:.15f} + 3e-10 + 0.00494]"
        f" = {A_up:.12f} (unrounded terms: {A_raw:.12f})")
    for Dc in P:
        qq = P[Dc]["LB"]
        say(f"   at D = {Dc:>6}: A_LB <= {C2UP2 * (qq['S_r'] + qq['Omega_r'] + qq['B2_r'] + TAIL_B):.9f}")
    ok_c0 = C2UP2 > 2 * C0_CAP and C2LOW < C0_CAP
    printed = (A_up <= float(PRINTED["A_LB"]) and ML24d >= float(PRINTED["M24"]) and ML15d >= float(PRINTED["M15"])
               and ds.shape[0] == PRINTED["n_d"])
    say(f"1.32034 > 2 C0 and 0.6601 < C0 (C0 <= {C0_CAP}, C0 >= 0.66016): {ok_c0}")
    say(f"printed: A_LB <= {PRINTED['A_LB']}, M_L(2,4) >= {PRINTED['M24']}, M_L(1,5) >= {PRINTED['M15']}, "
        f"{PRINTED['n_d']} moduli: {printed}")
    # the proof of Theorem B, in exact rationals of the printed decimals
    Q = {k: Fr(v) for k, v in THM_B.items()}
    A_, M24_, M15_ = Fr(PRINTED["A_LB"]), Fr(PRINTED["M24"]), Fr(PRINTED["M15"])
    w1 = 1 - Q["omega"]
    dB61 = Fr(61, 100) * Q["d_B"]
    E_ = (Q["beta_bar"] - w1) * A_ + dB61
    m_e = w1 * M24_ - Q["lam_e2"] * E_
    m_o = w1 * M15_ - Q["lam_o"] * E_
    C_be = 2 * ((w1 * M24_ / Q["lam_e2"] - dB61) / A_ + w1 - Q["reserve"])
    margins = (m_e > Fr(PRINTED["m_e"]) and m_o > Fr(PRINTED["m_o"]) and Fr(PRINTED["break_even"]) <= C_be
               < Fr(PRINTED["break_even"]) + Fr(1, 10 ** 6))
    say(f"Theorem B: 0.61 d_B = {float(dB61):.7f}, E = {float(E_):.9f}; m_e = {float(m_e):.10f} > {PRINTED['m_e']}, "
        f"m_o = {float(m_o):.10f} > {PRINTED['m_o']}; break-even mean constant for m_e = {float(C_be):.9f} "
        f"(printed {PRINTED['break_even']}): {margins}")
    for k, v in ctrl.items():
        say(f"control {k}: {'PASS' if v else 'FAIL'}")
    valid = all(ctrl.values()) and ok_c0 and printed and margins
    res = {"D": D, "PMAX": PMAX, "parts": {str(k): v for k, v in P.items()}, "controls": ctrl,
           "M_F24": MF24, "M_F15": MF15, "M_L24": ML24, "M_L15": ML15, "M_L24_down": ML24d, "M_L15_down": ML15d,
           "A_LB_up": A_up, "A_LB_unrounded_terms": A_raw, "n_moduli": int(ds.shape[0]),
           "theorem_B": {"inputs": THM_B, "E": str(E_), "m_e": str(m_e), "m_o": str(m_o), "break_even": str(C_be),
                         "m_e_float": float(m_e), "m_o_float": float(m_o), "break_even_float": float(C_be),
                         "holds": margins},
           "valid": valid}
    say(f"total {time.time() - t00:.1f} s")
    say(f"certificate {'VALID' if valid else 'NOT VALID'}")
    json.dump(res, open(OUT + ".json", "w", encoding="utf-8", newline="\n"), indent=1)
    open(OUT + ".txt", "w", encoding="utf-8", newline="\n").write("\n".join(lines) + "\n")
    return 0 if valid else 2


if __name__ == "__main__":
    sys.exit(main())

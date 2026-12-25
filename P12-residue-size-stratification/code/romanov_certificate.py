"""romanov_certificate.py - the lower bounds for Romanov's density in Section 17 of
"Residue-size stratification of upper-bound sieve constants".

Every number that enters a stated bound is an exact rational; no floating-point arithmetic is used.

Setting (Section 17).  l odd squarefree, P = ord_l 2.  For b mod l: U_b = {r mod P : (b - 2^r, l) = 1}, n_b = |U_b|,
  Q_b(g) = sum_{t mod g} |U_b cap (t + gZ)|^2 for g | P.  f(m) = prod_{p | m} 1/(p - 2), o_m = ord_m 2, g_m = (o_m, P),
  H_g = sum_{m odd squarefree, (m, l) = 1, g_m = g} f(m)/o_m, and W_b = sum_{g | P} g H_g Q_b(g).
  kappa = C0 P_l / (P log 2), P_l = prod_{p | l} (p - 1)/(p - 2).
  (i)  per-class bound:   d >= (1/(P phi(l) log 2)) sum_b n_b phi(C kappa W_b^+ / n_b),
       phi(x) = max_j (2j - x)/(j(j + 1)), attained at j = floor(x) + 1;
  (ii) cap 8 and budget:  d >= (1/(P phi(l) log 2)) [sum_b min_{0 <= Y <= 8 kappa W_b^+} (n_b phi(Y/n_b) + mu Y)
                                                     - mu C_tot C0 R0 P phi(l)/log 2],
       maximised exactly over the kinks mu in {0} u {1/(j(j+1)) : 1 <= j <= J + 2}, J = max_b floor(cap_b/n_b).
  W_b^+ = sum_g g H_g^{<=K} Q_b(g) + P n_b (R0 - S_K): the head H_g^{<=K} over m <= K = 2^24 with every term rounded up
  at scale 2^-56, S_K = sum_{m <= K} f(m)/o_m with every term rounded down.
Constants: log 2 between the partial sum of sum 1/(k 2^k) to k = 90 and that sum plus 1/(91 2^90);
  C0 <= prod_{3 <= p <= 10^5} p(p - 2)/(p - 1)^2, computed exactly and rounded up to 1e-18; R0 <= 1.937329 (Prop. 11.4).
Classes: the residues b mod l are grouped by their exclusion pattern, built by a product over the primes of l with
  the prime of largest order fixed by the rotation b -> 2b (U_{2b} = U_b + 1), and then by the key (n_b, Q_b(g)).

Control: Elsholtz and Schlage-Puchta, Math. Z. 288 (2018), at the modulus 2^24 - 1 with per-class constant 8 and the
  upper bounds S(t) of their Table 1 in place of the head and tail.  The code works at the radical 5592405 of 2^24 - 1;
  the density is the same, because (b - 2^r, 9) = 1 if and only if (b - 2^r, 3) = 1.

Usage:  python romanov_certificate.py      # writes ../results/romanov_certificate.{json,txt}
Requirements: Python 3.8+, numpy, numba.  About five minutes on 4 threads (NUMBA_NUM_THREADS); for the memory
needed see ../README.md.
"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
import numba as nb

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(os.path.dirname(HERE), "results")
KBITS = 24
K = 1 << KBITS
SB = 56
SC = 1 << SB
R0_UP = Fr(1937329, 10 ** 6)
NTHR = nb.config.NUMBA_NUM_THREADS
L0 = [3, 5, 7, 11, 13, 17, 31, 41, 241]
MODULI = {"ESP": [3, 5, 7, 13, 17, 241], "l0*61": L0 + [61], "l0*151": L0 + [151]}
ESP_SUP = {1: "1.01609", 2: "1.04568", 3: "1.02545", 4: "1.06517", 6: "1.08269", 8: "1.06864", 12: "1.12771",
           24: "1.14370"}                         # ESP, Table 1: upper bounds for S(t), t | 24
PRINTED_PARTIAL = {3: "1.9205786", 4: "1.9326970", 5: "1.9356721", 6: "1.9364218", 7: "1.9366119"}   # Section 11
CASES = [("l0*61", "class", "6.749476"), ("l0*151", "class", "6.645022"), ("l0*61", "budget", "6.645022"),
         ("l0*61", "budget", "6.749476")]
LINES = []


def out(s=""):
    print(s, flush=True)
    LINES.append(s)


def floor9(q):
    v = math.floor(Fr(q) * 10 ** 9)
    return "%d.%09d" % divmod(v, 10 ** 9)


# ------------------------------------------------------------------ exact constants
def log2_enclosure(n=90):
    lo = sum((Fr(1, k * 2 ** k) for k in range(1, n + 1)), Fr(0))
    return lo, lo + Fr(1, (n + 1) * 2 ** n)


def c0_upper(B=10 ** 5):
    s = np.ones(B + 1, bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, math.isqrt(B) + 1, 2):
        if s[i]:
            s[i * i::2 * i] = False
    pr = np.flatnonzero(s)
    pr = pr[pr >= 3].astype(object)
    q = Fr(math.prod((pr * (pr - 2)).tolist()), math.prod(((pr - 1) * (pr - 1)).tolist()))
    return Fr(-((-q.numerator * 10 ** 18) // q.denominator), 10 ** 18)


# ------------------------------------------------------------------ kernels
@nb.njit(cache=True, nogil=True)
def spf_sieve(n):
    spf = np.zeros(n + 1, np.int32)
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i] = i
            if i * i <= n:
                for j in range(i * i, n + 1, i):
                    if spf[j] == 0:
                        spf[j] = i
    return spf


@nb.njit(cache=True, nogil=True)
def igcd(a, b):
    while b:
        a, b = b, a % b
    return a


@nb.njit(cache=True, nogil=True)
def pow2mod(e, p):
    r = 1
    b = 2 % p
    while e > 0:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


@nb.njit(cache=True, nogil=True)
def order2(p, spf):
    e = p - 1
    t = p - 1
    while t > 1:
        q = spf[t]
        while t % q == 0:
            t //= q
        while e % q == 0 and pow2mod(e // q, p) == 1:
            e //= q
    return e


@nb.njit(parallel=True, cache=True, nogil=True)
def prime_orders(spf, n):
    o = np.zeros(n + 1, np.int64)
    for p in nb.prange(3, n + 1):
        if spf[p] == p:
            o[p] = order2(p, spf)
    return o


@nb.njit(cache=True, nogil=True)
def build_om(spf, op, n):
    om = np.zeros(n + 1, np.int64)
    den = np.zeros(n + 1, np.int64)
    om[1] = 1
    den[1] = 1
    for m in range(3, n + 1, 2):
        p = spf[m]
        m1 = m // p
        if m1 == 1:
            om[m] = op[p]
            den[m] = p - 2
        elif m1 % p == 0 or om[m1] == 0:
            continue
        else:
            a = om[m1]
            b = op[p]
            om[m] = a // igcd(a, b) * b
            den[m] = den[m1] * (p - 2)
    return om, den


@nb.njit(parallel=True, cache=True, nogil=True)
def head_sums(om, den, n, lpr, P, divs, cuts, nthr):
    nd = divs.shape[0]
    nc = cuts.shape[0]
    accH = np.zeros((nthr, nd), np.int64)
    accS = np.zeros((nthr, nc), np.int64)
    chunk = n // nthr + 1
    for t in nb.prange(nthr):
        lo = 1 + t * chunk
        hi = min(n + 1, lo + chunk)
        for m in range(lo, hi):
            o = om[m]
            if o == 0:
                continue
            D = den[m] * o
            q = (1 << 56) // D
            r = (1 << 56) - q * D
            for ci in range(nc):
                if m <= cuts[ci]:
                    accS[t, ci] += q
            cop = True
            for p in lpr:
                if m % p == 0:
                    cop = False
                    break
            if cop:
                g = igcd(o, P)
                gi = 0
                while divs[gi] != g:
                    gi += 1
                accH[t, gi] += q + (1 if r > 0 else 0)
    return accH.sum(axis=0), accS.sum(axis=0)


@nb.njit(parallel=True, cache=True, nogil=True)
def pattern_stats(mlo, mhi, P, divs, offs, tot):
    R = mlo.shape[0]
    nd = divs.shape[0]
    res = np.zeros((R, nd + 1), np.int32)
    for i in nb.prange(R):
        cnt = np.zeros(tot, np.int32)
        n = 0
        a = mlo[i]
        b = mhi[i]
        for r in range(P):
            if r < 64:
                bit = (a >> np.uint64(r)) & np.uint64(1)
            else:
                bit = (b >> np.uint64(r - 64)) & np.uint64(1)
            if bit == 0:
                n += 1
                for gi in range(nd):
                    cnt[offs[gi] + r % divs[gi]] += 1
        res[i, 0] = n
        for gi in range(nd):
            s = 0
            for t in range(divs[gi]):
                c = cnt[offs[gi] + t]
                s += c * c
            res[i, gi + 1] = s
    return res


# ------------------------------------------------------------------ classes
def divisors(P):
    d = np.arange(1, P + 1)
    return d[P % d == 0].astype(np.int64)


def coset_masks(o, P):
    r = np.arange(P)
    s = (r[None, :] % o) == np.arange(o)[:, None]
    w = np.where(r < 64, np.left_shift(np.uint64(1), (r % 64).astype(np.uint64)), np.uint64(0))
    wh = np.where(r >= 64, np.left_shift(np.uint64(1), (r % 64).astype(np.uint64)), np.uint64(0))
    lo = np.bitwise_or.reduce(np.where(s, w[None, :], np.uint64(0)), axis=1)
    hi = np.bitwise_or.reduce(np.where(s, wh[None, :], np.uint64(0)), axis=1)
    return lo.astype(np.uint64), hi.astype(np.uint64)


def dedup(lo, hi, m):
    order = np.lexsort((lo, hi))
    lo, hi, m = lo[order], hi[order], m[order]
    new = np.ones(lo.shape[0], bool)
    new[1:] = (lo[1:] != lo[:-1]) | (hi[1:] != hi[:-1])
    idx = np.flatnonzero(new)
    return lo[idx], hi[idx], np.add.reduceat(m, idx)


def class_patterns(prs, ords, P):
    """multiset of exclusion masks (bit r set if r is not in U_b), rotation-reduced at the prime of largest order"""
    piv = int(np.argmax(ords))
    lo = np.zeros(1, np.uint64)
    hi = np.zeros(1, np.uint64)
    mult = np.ones(1, np.int64)
    for k in range(len(prs)):
        if k == piv:
            continue
        p, o = int(prs[k]), int(ords[k])
        clo, chi = coset_masks(o, P)
        nlo = np.concatenate([(lo[:, None] | clo[None, :]).ravel(), lo])
        nhi = np.concatenate([(hi[:, None] | chi[None, :]).ravel(), hi])
        nm = np.concatenate([np.repeat(mult, o), mult * (p - o)])
        lo, hi, mult = dedup(nlo, nhi, nm)
    p, o = int(prs[piv]), int(ords[piv])
    clo, chi = coset_masks(o, P)
    lo2 = np.concatenate([lo | clo[0], lo])
    hi2 = np.concatenate([hi | chi[0], hi])
    m2 = np.concatenate([mult * o, mult * (p - o)])
    return dedup(lo2, hi2, m2)


def class_keys(prs, ords, P, divs):
    lo, hi, mult = class_patterns(prs, ords, P)
    offs = np.concatenate([[0], np.cumsum(divs)[:-1]]).astype(np.int64)
    st = pattern_stats(lo, hi, P, divs, offs, int(divs.sum()))
    keys, inv = np.unique(st, axis=0, return_inverse=True)
    inv = inv.ravel()
    order = np.argsort(inv, kind="stable")
    idx = np.flatnonzero(np.r_[True, inv[order][1:] != inv[order][:-1]])
    km = np.add.reduceat(mult[order], idx)
    return keys, km, lo.shape[0]


# ------------------------------------------------------------------ exact evaluation
def obj(a):
    return a if a.dtype == object else a.astype(np.int64).astype(object)


def W_plus(keys, divs, P, Hn, S_lo_int):
    """W_b^+ = WN / WD per key: head plus P n_b tau, tau = R0 - S_K"""
    n = obj(keys[:, 0])
    head = sum((obj(keys[:, gi + 1]) * (int(divs[gi]) * int(Hn[gi])) for gi in range(len(divs))),
               np.zeros(len(n), dtype=object))
    tau_num = 1937329 * SC - int(S_lo_int) * 10 ** 6
    assert tau_num > 0
    return n, head * 10 ** 6 + n * (P * tau_num), 10 ** 6 * SC


def W_table(keys, divs, Stab):
    """control: W = sum_c A(c) S((c, P)) = sum_t S(t) sum_{t | g | P} mu(g/t) Q(g)"""
    def mob(x):
        r, p, y = 1, 2, x
        while p * p <= y:
            if y % p == 0:
                y //= p
                if y % p == 0:
                    return 0
                r = -r
            p += 1
        return -r if y > 1 else r
    dl = [int(d) for d in divs]
    Q = {d: obj(keys[:, gi + 1]) for gi, d in enumerate(dl)}
    den = 10 ** 5
    W = np.zeros(keys.shape[0], dtype=object)
    for t in dl:
        At = sum((Q[g] * mob(g // t) for g in dl if g % t == 0), np.zeros(keys.shape[0], dtype=object))
        W = W + At * int(Fr(Stab[t]) * den)
    return obj(keys[:, 0]), W, den


def per_class(n, WN, WD, mult, X):
    """sum_b mult n phi(X W / n), exact; X a Fraction"""
    A = WN * X.numerator
    B = n * (X.denominator * WD)
    j = A // B + 1
    num = 2 * j * B - A
    mo = obj(mult)
    tot = Fr(0)
    for jj in sorted(set(j.tolist())):
        sel = np.asarray(j == jj, dtype=bool)
        tot += Fr(int(np.sum(mo[sel] * num[sel])), jj * (jj + 1))
    return tot / (X.denominator * WD)


def budget_value(n, WN, WD, mult, X, Bud, mu):
    """sum_b mult min_{0 <= Y <= cap_b}[n phi(Y/n) + mu Y] - mu Bud, cap_b = X W_b; exact"""
    capA = WN * X.numerator
    D = X.denominator * WD
    mo = obj(mult)
    tot = Fr(0)
    if mu == 0:
        clip = np.ones(len(n), bool)
        jst = None
    else:
        jst = 0
        while (jst + 1) * (jst + 2) * mu < 1:
            jst += 1
        clip = np.asarray(capA < n * (jst * D), dtype=bool)
    if clip.any():
        nc, Ac, mc = n[clip], capA[clip], mo[clip]
        Bc = nc * D
        j = Ac // Bc + 1
        num = 2 * j * Bc - Ac
        for jj in sorted(set(j.tolist())):
            sel = np.asarray(j == jj, dtype=bool)
            tot += Fr(int(np.sum(mc[sel] * num[sel])), jj * (jj + 1) * D)
        tot += mu * Fr(int(np.sum(mc * Ac)), D)
    if jst is not None and (~clip).any():
        tot += Fr(int(np.sum(mo[~clip] * n[~clip]))) * (Fr(1, jst + 1) + mu * jst)
    return tot - mu * Bud


def budget_best(n, WN, WD, mult, X, Bud):
    capA = WN * X.numerator
    D = X.denominator * WD
    J = int(max((capA // (n * D)).tolist()))
    cands = [Fr(0)] + [Fr(1, j * (j + 1)) for j in range(1, J + 3)]
    vals = [(budget_value(n, WN, WD, mult, X, Bud, mu), mu) for mu in cands]
    v, mu = max(vals, key=lambda x: x[0])
    return v, mu, J


# ------------------------------------------------------------------ main
def modulus_data(prl, spf):
    prs = np.array(prl, np.int64)
    ords = np.array([order2(int(p), spf) for p in prs], np.int64)
    P = int(np.lcm.reduce(ords))
    Pl = Fr(1)
    for p in prs.tolist():
        Pl *= Fr(p - 1, p - 2)
    return prs, ords, P, int(np.prod(prs)), int(np.prod(prs - 1)), Pl


def main():
    t0 = time.time()
    l2lo, l2hi = log2_enclosure()
    C0u = c0_upper()
    out("romanov_certificate.py: Section 17, exact rationals; %d threads" % NTHR)
    out("log 2 in [%s, %s] (difference %.1e); C0 <= %s" % (float(l2lo), float(l2hi), float(l2hi - l2lo), C0u))
    spf = spf_sieve(K)
    op = prime_orders(spf, K)
    om, den = build_om(spf, op, K)
    out("orders and f(m) for m <= 2^%d: %.1f s" % (KBITS, time.time() - t0))
    cuts = np.array([10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, K], np.int64)
    res = {"K": K, "R0_up": str(R0_UP), "C0_up": str(C0u), "log2_lo": str(l2lo), "log2_hi": str(l2hi), "moduli": {}}
    md = {}
    S_lo = None
    for name, prl in MODULI.items():
        tm = time.time()
        prs, ords, P, l, phil, Pl = modulus_data(prl, spf)
        divs = divisors(P)
        Hn, Sc = head_sums(om, den, K, prs, P, divs, cuts, NTHR)
        if S_lo is None:
            S_lo = int(Sc[-1])
            agree = all(abs(Fr(int(Sc[k - 3]), SC) - Fr(PRINTED_PARTIAL[k])) <= Fr(101, 10 ** 9) for k in range(3, 8))
            out("partial sums sum_{m <= 10^k} f(m)/o_m, k = 3..7: %s; agree with Section 11 to the printed digits: %s"
                % (["%.10f" % (int(x) / SC) for x in Sc[:5]], agree))
            out("S_K (K = 2^24, rounded down) = %.10f; R0 - S_K = %.6e" % (int(Sc[-1]) / SC, float(R0_UP - Fr(S_lo, SC))))
            res["S_K_lo"] = str(Fr(S_lo, SC))
        keys, km, nrows = class_keys(prs, ords, P, divs)
        total = int(km.sum())
        empty = int(km[keys[:, 0] == 0].sum())
        keep = keys[:, 0] > 0
        md[name] = dict(P=P, l=l, phil=phil, Pl=Pl, divs=divs, Hn=Hn, keys=keys[keep], km=km[keep])
        out("modulus %s: l = %d, P = %d, orders %s; %d pattern rows, %d keys, multiplicity %d (= l: %s), %d classes "
            "with U_b empty; %.1f s" % (name, l, P, ords.tolist(), nrows, int(keep.sum()), total, total == l, empty,
                                       time.time() - tm))
        res["moduli"][name] = {"primes": prl, "l": l, "P": P, "rows": int(nrows), "keys": int(keep.sum()),
                               "multiplicity_ok": total == l, "empty_classes": empty,
                               "H_g_up": {str(int(d)): str(Fr(int(h), SC)) for d, h in zip(divs, Hn)}}
        if total != l:
            out("class multiplicities do not sum to l: FAILED")
            return 1

    def kappa_up(m):
        return C0u * m["Pl"] / (m["P"] * l2lo)

    def norm_lo(m):
        return Fr(1) / (m["P"] * m["phil"] * l2hi)

    E = md["ESP"]
    n_, WN, WD = W_table(E["keys"], E["divs"], ESP_SUP)
    esp = {}
    for C in ("8", "7.8209", "2"):
        esp[C] = per_class(n_, WN, WD, E["km"], Fr(C) * kappa_up(E)) * norm_lo(E)
        out("control (ESP inputs, modulus 2^24 - 1), per-class constant %s: d >= %s" % (C, floor9(esp[C])))
    ctrl = floor9(esp["8"])[:7] == "0.10788"
    out("control agrees with the value 0.10788 of ESP, Section 3: %s" % ctrl)
    res["control"] = {C: {"exact": str(v), "floor9": floor9(v)} for C, v in esp.items()}
    res["control"]["agrees"] = ctrl
    res["bounds"] = {}
    for name, kind, C in CASES:
        m = md[name]
        n_, WN, WD = W_plus(m["keys"], m["divs"], m["P"], m["Hn"], S_lo)
        if kind == "class":
            v = per_class(n_, WN, WD, m["km"], Fr(C) * kappa_up(m)) * norm_lo(m)
            extra = {}
            out("modulus %s, per-class constant %s: d >= %s" % (name, C, floor9(v)))
        else:
            Bud = Fr(C) * C0u * R0_UP * m["P"] * m["phil"] / l2lo
            lb, mu, J = budget_best(n_, WN, WD, m["km"], 8 * kappa_up(m), Bud)
            v = lb * norm_lo(m)
            extra = {"mu": str(mu), "J": J}
            out("modulus %s, per-class constant 8 and budget %s: mu = %s (J = %d): d >= %s" % (name, C, mu, J, floor9(v)))
        res["bounds"]["%s|%s|%s" % (name, kind, C)] = dict(exact=str(v), floor9=floor9(v), **extra)
    ok = ctrl
    out("total %.1f s" % (time.time() - t0))
    out("certificate %s" % ("VALID" if ok else "FAILED"))
    res["valid"] = ok
    os.makedirs(OUTDIR, exist_ok=True)
    with open(os.path.join(OUTDIR, "romanov_certificate.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(res, f, indent=1)
    with open(os.path.join(OUTDIR, "romanov_certificate.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(LINES) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

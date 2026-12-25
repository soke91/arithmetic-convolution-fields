# -*- coding: utf-8 -*-
r"""profile_certificate.py - the certified profile of Section 10 (Proposition 10.2, Tables 1 and 2) of
"Residue-size stratification of upper-bound sieve constants".

For each parameter set of results/profile_parameters.json this script encloses the constant C_1(alpha; P) of
(18) in an interval [C1_dn, C1_up], with the level functions (4)-(6) of Section 2 at theta = 7/32, and evaluates the
averages used in the paper in exact rational arithmetic:

    Cbar      = sum_{i=1}^{20} C1_up(i/20) ((i/20)^2 - ((i-1)/20)^2)                      (Proposition 10.2)
    Cbar^(2)  = C1_up(alpha_1) alpha_1^2 + C1_up(1) (1 - alpha_1^2),  alpha_1 = 183/200       (Proposition 10.2)
    Cbar^(w)  = sum_{i=1}^{20} C1_up(i/20) (x_i^2 - x_{i-1}^2),  x_i = min(1, 100 i/1999)     (Section 16)
    beta_bar  = Cbar^(w)/2 + 0.0003                                                         (Section 16)

The enclosure at alpha_1 = 183/200 is evaluated at the double alpha_1_double = 0.915 + 1e-9 > 183/200 of the data
file; every entry of the level functions is non-increasing in alpha, so this is valid at 183/200.  The enclosure
at alpha_i = i/20 is evaluated at the double nearest to i/20 (checked; the difference is below 1e-16).  Every
entry of the level functions and of the conditions (5) is Lipschitz in alpha*theta with constant at most 2, so this
moves each of them by less than 1e-16, which the absolute pads 1e-12 of (e) cover; admissibility (Section 7.3) is
checked at i/20 itself.

METHOD (Section 10.1).  No step is an estimate.
  (a) F, f.  F = 2e^g/s on (0,3], f = 0 on (0,2], f = 2e^g log(s-1)/s on [2,4], and beyond
      sF(s) = 2e^g + int_2^{s-1} f,  sf(s) = 2e^g log 3 + int_3^{s-1} F.  F decreases and f increases, so the
      lower and upper Darboux sums on a grid of step 2^-21 up to s = 32 enclose them (Kahan sums, stored every
      2^-16); for s >= 32, 1 <= F(s) <= F_hi(32) and f_lo(32) <= f(s) <= 1.
  (b) omega.  omega = 0 on (-inf,1), 1/u on [1,2], (1+log(u-1))/u on [2,3] (|omega'| <= 1/4 there), and
      u omega(u) = 1 + int_1^{u-1} omega beyond: cell enclosures on a grid of step 2^-16 up to 8, coarsened to
      cells of width 2^-10; omega <= 0.5676 on [2, inf).
  (c) Lemma 10.1: every G-integrand is monotone in each variable, so upper and lower Darboux sums on box grids,
      evaluated at the extreme corners, enclose the integrals.  The grids are log-uniform between the breakpoints
      eps_B, 0.02, rho', tau_1, mu, tau_2, tau_3, rho.  The diagonal regions u <= t, v <= u carry their exact
      weights in log coordinates; the psi-indicators are evaluated with a tolerance 1e-12 in the safe direction.
  (d) I_n, J_n: box enclosures of the argument of omega; boxes on an ordering diagonal count fully in the upper sum
      and not at all in the lower sum.  An I_n or J_n is set to 0 only after an exact rational check that its
      support is empty.
  (e) Floating point, model (F1)-(F3) of Section 10.2: every sieve-function argument gets a relative pad 1e-13
      and an absolute pad 1e-12, every table value 1e-14 relative and 1e-13 absolute; every box sum carries the
      pad 1e-9 * sum|terms|, which covers recursive summation since every row has fewer than 10^6 roundings
      (checked in every kernel call); powers in the diagonal weights are repeated multiplications with outward
      factors 1 +- 2^-50, and the series of those weights is enclosed and must be tight to 1e-13 relative; the
      actual float grid nodes are checked to satisfy delta <= (b - a)/a <= 1/16 exactly, so np.exp only places
      nodes.  Only log (and expm1 in one weight) enter a bound; e^gamma and log 3 come from mpmath at 40 digits.
  (f) Admissibility (Section 7.3) is checked in exact rationals of the stored doubles; rho < T_alpha is checked
      with the bisected T_alpha; the positivity conditions (17) are checked by the enclosures themselves (the
      lower bound of every argument of F is positive).

CONTROLS (printed; the run fails if one of the first four fails).
  * F(4), f(5) and omega(3.5) from mpmath quadrature lie inside the table enclosures.
  * Every parameter set is admissible, every argument of F is positive, rho < T_alpha.
  * The grid spacing, the diagonal-weight enclosures and the row lengths satisfy (e).
  * The printed Table 1 (six decimals, lower ends rounded down, upper ends rounded up), Table 2 (six decimals)
    and the caps of Proposition 10.2 and Section 16 follow from the computed endpoints.
  * Lichtman's tables of I_9, ..., I_21 [Lic23, pp. 32-33] and [Lic25, p. 35] are reproduced with omega extended
    by 1 on (-inf, 1) and J_n omitted (each printed entry within max(1e-3 |entry|, one unit of its last digit) of
    the enclosure, each printed sum within the sum of those units); the change of his totals at (7.12) and (7.14)
    when I_n is replaced by I_n + J_n is reported (Section 7.3).

Usage (from the directory code/):
    python profile_certificate.py              # the 21 enclosures and all checks; about 5 minutes on 4 threads
    python profile_certificate.py --compare    # also Lichtman's level at the same 21 points (about 5 minutes more)
Requirements: Python 3.8+, numpy, numba, mpmath.  Output: ../results/profile_certificate.{json,txt}
(with --compare: ../results/profile_compare.{json,txt}).  Every double in the JSON files is written in its
shortest round-trip form, so it is the exact value.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr

os.environ.setdefault("NUMBA_NUM_THREADS", "4")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np  # noqa: E402
import numba  # noqa: E402
from numba import njit, prange  # noqa: E402
import mpmath  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RESDIR = os.path.join(os.path.dirname(HERE), "results")
PARAMS = os.path.join(RESDIR, "profile_parameters.json")

mpmath.mp.dps = 40
EG2 = float(2 * mpmath.exp(mpmath.euler))
EG2_LO, EG2_HI = EG2 * (1 - 1e-15), EG2 * (1 + 1e-15)
L3 = float(2 * mpmath.exp(mpmath.euler) * mpmath.log(3))
L3_LO, L3_HI = L3 * (1 - 1e-15), L3 * (1 + 1e-15)
FIVE_EG_LO = float(5 * mpmath.exp(mpmath.euler)) * (1 - 1e-15)
FIVE_EG_HI = float(5 * mpmath.exp(mpmath.euler)) * (1 + 1e-15)
TH = 0.21875                                 # 7/32, exact in binary
EPS = 0.002                                  # eps_B

# resolution
NF_EXP, ST_EXP, S_MAX = 21, 16, 32          # F, f: fine step 2^-21, stored step 2^-16, s up to 32
HST = 1.0 / (1 << ST_EXP)
INV_HST = float(1 << ST_EXP)
WF_EXP, WC_EXP, W_MAX = 16, 10, 8           # omega: fine 2^-16, coarse cells 2^-10, u up to 8
INV_HW = float(1 << WC_EXP)
OMEGA_SUP = 0.5676
V0 = 0.02                                    # G-grid: coarse below V0, fine above
D_COARSE, D_FINE = 0.05, 0.004               # log-steps of the G-grid (three-variable integrals)
D_FINE2 = 0.0005                             # log-step of the G-grid for the one- and two-variable integrals
D_I3, D_I4 = 0.002, 0.01                     # log-steps of the I-grid for k = 3 and k = 4
ETA = 1e-12
SUMPAD = 1e-9
ROWMAX = 1_000_000                           # row length + number of rows, every kernel call
U53 = math.ldexp(1.0, -53)                   # unit roundoff, exact
PUP = 1.0 + math.ldexp(1.0, -50)             # outward factors, exact
PDN = 1.0 - math.ldexp(1.0, -50)
DELTA_G, DELTA_I, QMAX = 4.802e-4, 1.902e-3, 0.0625
ENC_REL = 1e-13

# Lichtman's printed tables of I_n (Lic23 p. 32 at (7.12), p. 33 at (7.14); Lic25 p. 35 at (6.21)) and their sums
LIC_SETS = {"(7.12)": dict(rho=0.275, rp=0.12313, t1=0.163, t2=0.211, t3=0.24589),
            "(7.14)": dict(rho=0.2445, rp=0.128, t1=0.163, t2=0.205, t3=0.224),
            "(6.21)": dict(rho=0.27195, rp=0.12313, t1=0.16288, t2=0.20867, t3=0.24589)}
LIC_TABLES = {
    "(7.12)": ({9: "0.0330294", 10: "0.0247846", 11: "0.0084670", 12: "0.0167535", 13: "0.0566827",
                14: "0.0264459", 15: "0.0136088", 16: "0.0000988", 17: "0.000282", 18: "0.000287", 19: "0.000231",
                20: "<=3.80e-6", 21: "<=1.02e-8"}, "0.180677"),
    "(7.14)": ({9: "0.0153459", 10: "0.0130481", 11: "0.0023251", 12: "0.0095937", 13: "0.0296655",
                14: "0.0093697", 15: "0.0048386", 16: "<=1.19e-5", 17: "<=4.63e-5", 18: "<=6.53e-5", 19: "0.000109",
                20: "<=9.20e-7", 21: "<=2.62e-9"}, "0.084421"),
    "(6.21)": ({9: "0.0332157", 10: "0.0228322", 11: "0.0092564", 12: "0.0150101", 13: "0.0547244",
                14: "0.0260202", 15: "0.0124636", 16: "0.0001314", 17: "0.000315", 18: "0.000269", 19: "0.000164",
                20: "<=2.70e-6", 21: "<=5.50e-9"}, "0.174404"),
}
# Lichtman's totals at (7.12) (alpha = 0) and (7.14) (alpha = 1), with the mu of his computation
LIC_TOTALS = {"(7.12)": (0.0, 0.1995, "3.22899"), "(7.14)": (1.0, 0.1953125, "3.39064")}

# the printed Table 1 (lower ends rounded down, upper ends rounded up) and the caps of the paper
TABLE1 = {1: ("6.444314", "6.466519"), 2: ("6.444396", "6.466495"), 3: ("6.445659", "6.467271"),
          4: ("6.448602", "6.469870"), 5: ("6.454841", "6.475673"), 6: ("6.467116", "6.487628"),
          7: ("6.483200", "6.503791"), 8: ("6.500097", "6.520492"), 9: ("6.518068", "6.538354"),
          10: ("6.536355", "6.556768"), 11: ("6.555800", "6.576012"), 12: ("6.576051", "6.596144"),
          13: ("6.597254", "6.617122"), 14: ("6.618792", "6.639076"), 15: ("6.641473", "6.661546"),
          16: ("6.665067", "6.685253"), 17: ("6.689263", "6.709835"), 18: ("6.714348", "6.734712"),
          19: ("6.739647", "6.759819"), 20: ("6.765173", "6.784973")}
ALPHA1_PRINTED = ("6.722561", "6.742575")
CAPS = dict(Cbar="6.6450214", Cbar6="6.645022", Cbar2="6.749476", Cbar_w="6.644881340", beta_bar="3.322740670")
T_MARGIN_PRINTED = "0.0128"


class CheckFail(Exception):
    pass


STATS = dict(dl_min_G=1e300, dl_max_G=0.0, dl_min_I=1e300, dl_max_I=0.0, q_min_G=1e300, q_min_I=1e300,
             q_max=0.0, enc_width=0.0, rows_max=0, ngrids=0)


def check_rows(row_len, nrows, where):
    n = int(row_len) + int(nrows)
    STATS["rows_max"] = max(STATS["rows_max"], n)
    if n >= ROWMAX:
        raise CheckFail("%s: row length %d + rows %d >= %d" % (where, row_len, nrows, ROWMAX))


# ---------------------------------------------------------------- (a) F, f enclosures
@njit(cache=True, nogil=True)
def build_Ff(eg2lo, eg2hi, l3lo, l3hi, nf_exp, st_exp, smax):
    NF = 1 << nf_exp
    h = 1.0 / NF
    stride = 1 << (nf_exp - st_exp)
    ntot = smax * NF
    nst = smax * (1 << st_exp) + 1
    Flo = np.empty(nst)
    Fhi = np.empty(nst)
    flo = np.empty(nst)
    fhi = np.empty(nst)
    R = NF + 1
    Iflo = np.zeros(R)
    Ifhi = np.zeros(R)
    IFlo = np.zeros(R)
    IFhi = np.zeros(R)
    sflo = 0.0; sfhi = 0.0; sFlo = 0.0; sFhi = 0.0      # running sums
    cflo = 0.0; cfhi = 0.0; cFlo = 0.0; cFhi = 0.0      # Kahan compensations
    prev_flo = 0.0
    prev_Fhi = 0.0
    PR = 1e-14
    PA = 1e-13
    for i in range(ntot + 1):
        s = i * h
        if i == 0:
            Fl = 1e300
            Fh = 1e300
        elif i <= 3 * NF:
            Fl = eg2lo / s * (1.0 - PR)
            Fh = eg2hi / s * (1.0 + PR)
        else:
            j = (i - NF) % R
            Fl = (eg2lo + Iflo[j] - PA) / s * (1.0 - PR)
            Fh = (eg2hi + Ifhi[j] + PA) / s * (1.0 + PR)
        if i <= 2 * NF:
            fl = 0.0
            fh = 0.0
        elif i <= 4 * NF:
            L = math.log(s - 1.0)
            fl = eg2lo * L / s * (1.0 - PR)
            fh = eg2hi * L / s * (1.0 + PR)
        else:
            j = (i - NF) % R
            fl = (l3lo + IFlo[j] - PA) / s * (1.0 - PR)
            fh = (l3hi + IFhi[j] + PA) / s * (1.0 + PR)
        if i > 2 * NF:          # int_2^s f, cell [s-h, s]; f increasing
            y = h * fh - cfhi
            t = sfhi + y
            cfhi = (t - sfhi) - y
            sfhi = t
            y = h * prev_flo - cflo
            t = sflo + y
            cflo = (t - sflo) - y
            sflo = t
        if i > 3 * NF:          # int_3^s F, cell [s-h, s]; F decreasing
            y = h * prev_Fhi - cFhi
            t = sFhi + y
            cFhi = (t - sFhi) - y
            sFhi = t
            y = h * Fl - cFlo
            t = sFlo + y
            cFlo = (t - sFlo) - y
            sFlo = t
        k = i % R
        Ifhi[k] = sfhi
        Iflo[k] = sflo
        IFhi[k] = sFhi
        IFlo[k] = sFlo
        prev_flo = fl
        prev_Fhi = Fh
        if i % stride == 0:
            m = i // stride
            Flo[m] = Fl
            Fhi[m] = Fh
            flo[m] = fl
            fhi[m] = fh
    return Flo, Fhi, flo, fhi


@njit(cache=True, nogil=True, inline="always")
def F_up(s, Fhi):
    """upper bound for F(s') at every s' >= s"""
    if s <= 0.0:
        return 1e300
    if s <= 3.0:
        return EG2_HI / s * (1.0 + 1e-15)
    if s >= S_MAX:
        return Fhi[Fhi.shape[0] - 1]
    return Fhi[int(s * INV_HST)]


@njit(cache=True, nogil=True, inline="always")
def F_dn(s, Flo):
    """lower bound for F(s') at every s' <= s (s > 0)"""
    if s <= 0.0:
        return 0.0
    if s <= 3.0:
        return EG2_LO / s * (1.0 - 1e-15)
    if s >= S_MAX:
        return 1.0
    x = s * INV_HST
    k = int(x)
    if k < x:
        k += 1
    return Flo[k]


@njit(cache=True, nogil=True, inline="always")
def f_up(s, fhi):
    """upper bound for f(s') at every s' <= s"""
    if s <= 2.0:
        return 0.0
    if s <= 4.0:
        return EG2_HI * math.log(s - 1.0) / s * (1.0 + 1e-14)
    if s >= S_MAX:
        return 1.0
    x = s * INV_HST
    k = int(x)
    if k < x:
        k += 1
    return fhi[k]


@njit(cache=True, nogil=True, inline="always")
def f_dn(s, flo):
    """lower bound for f(s') at every s' >= s"""
    if s <= 2.0:
        return 0.0
    if s <= 4.0:
        return EG2_LO * math.log(s - 1.0) / s * (1.0 - 1e-14)
    if s >= S_MAX:
        return flo[flo.shape[0] - 1]
    return flo[int(s * INV_HST)]


@njit(cache=True, nogil=True, inline="always")
def sup_(x):
    """x moved outward upward"""
    return x + abs(x) * 1e-13 + 1e-12


@njit(cache=True, nogil=True, inline="always")
def sdn_(x):
    return x - abs(x) * 1e-13 - 1e-12


# ---------------------------------------------------------------- level functions (4)-(6), theta = 7/32
# rep = 1: the level functions (4)-(6) of the paper (cut-off at T_alpha, entries 1 - 2 t2 - t3 and E_4).
# rep = 0: Lichtman's three-variable level without the second w-branch, used only for comparison.
@njit(cache=True, nogil=True, inline="always")
def phi(x, ath):
    """theta_alpha(x) - x"""
    a = 0.5 * (1.0 - x)
    b = (1.0 - 1.0625 * x) / 1.21875 - x
    c = 1.0 - 0.5 * (ath + 3.0 * x) - x
    return min(a, min(b, c))


@njit(cache=True, nogil=True, inline="always")
def e4(v, ath):
    """E_4(v)"""
    y = min(2.0 / 3.0 - 0.5 * v, (17.0 / 3.0 - ath - 4.0 * v) / 9.0)
    y = min(y, (4.0 / 3.0 + 3.0 * (1.0 - v)) / 7.0)
    y = min(y, (4.5625 / 3.0 + 3.5625 * (1.0 - v)) / 8.125)
    return max(2.0 / 3.0 - v, y)


@njit(cache=True, nogil=True, inline="always")
def keep(x, ath, d):
    """x <= T_alpha: the conditions (5) at theta = theta_alpha(x), with tolerance 1e-12 in the direction d"""
    th = phi(x, ath) + x
    c = ath + th + 5.0 * x - 2.0
    c = max(c, ath + 1.0 / 3.0 + 2.0 * th - 1.0 + 5.0 * x - 2.0)
    c = max(c, 2.0 / 3.0 + 2.0 * th - 1.0 + 4.0 * x - 2.0)
    c = max(c, x - 1.0 / 3.0)
    if d > 0:
        return c <= 1e-12
    return c <= -1e-12


@njit(cache=True, nogil=True, inline="always")
def wM(u, v, ath, rep):
    """the minimum in w(., u, v)"""
    if rep == 1:
        return min((4.125 - 2.125 * v) / 6.6875, min((5.0 - ath - 3.0 * v) / 8.0, min(1.0 - 2.0 * u - v,
                                                                                         e4(v, ath))))
    return min((4.125 - 2.125 * v) / 6.6875, min((5.0 - ath - 3.0 * v) / 8.0, 1.0 - 2.0 * u))


@njit(cache=True, nogil=True, inline="always")
def ind(x, y, d):
    if d > 0:
        return x >= y - ETA
    return x >= y + ETA


@njit(cache=True, nogil=True, inline="always")
def Nfun(t, u, v, d, ath, rep):
    """theta^c(t,u,v) - t - u - v; d = +1 upper bound, -1 lower bound"""
    S = t + u + v
    if rep == 1:
        r = -S
        if keep(t, ath, d):
            r = max(r, phi(t, ath) - u - v)
        if keep(t + u, ath, d):
            r = max(r, phi(t + u, ath) - v)
        if keep(S, ath, d):
            r = max(r, phi(S, ath))
    else:
        r = phi(t, ath) - u - v
        r = max(r, phi(u, ath) - t - v)
        r = max(r, phi(t + u, ath) - v)
        r = max(r, phi(S, ath))
        r = max(r, -S)
    M = wM(u, v, ath, rep)
    if ind(M, 0.5 * (1.0 + t), d):
        r = max(r, M - S)
    x = phi(t + v, ath) + t + v
    if ind(x, t + 2.0 * u + v, d) and (rep == 0 or keep(t + v, ath, d)):
        r = max(r, x - S)
    x = phi(u + v, ath) + u + v
    if ind(x, 2.0 * t + u + v, d) and (rep == 0 or keep(u + v, ath, d)):
        r = max(r, x - S)
    if d > 0:
        return r + 1e-12
    return r - 1e-12


# ---------------------------------------------------------------- (c) kernels on the G-grid
@njit(parallel=True, cache=True, nogil=True)
def k3(M, wl, wq, dtu, duv, dtuv, ia, ib, ja, jb, ka, kb, cu, cv, ath, rep, flo, fhi):
    """int int int (f(N/v) - 1) dv/v^2 du/u dt/t over t-cells [ia,ib), u-cells [ja,jb) (u <= t if cu),
       v-cells [ka,kb) (v <= u if cv).  Integrand non-increasing in t, u, v: upper sum at lower corners."""
    n = ib - ia
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    for ii in prange(n):
        i = ia + ii
        tl = M[i]
        th = M[i + 1]
        jhi = min(jb, i + 1) if cu else jb
        sU = 0.0
        sL = 0.0
        sA = 0.0
        for j in range(ja, jhi):
            ul = M[j]
            uh = M[j + 1]
            khi = min(kb, j + 1) if cv else kb
            for k in range(ka, khi):
                vl = M[k]
                vh = M[k + 1]
                if cu and j == i:
                    if cv and k == j:
                        W = dtuv[i]
                    else:
                        W = dtu[i] * wq[k]
                else:
                    if cv and k == j:
                        W = wl[i] * duv[j]
                    else:
                        W = wl[i] * wl[j] * wq[k]
                gU = f_up(sup_(Nfun(tl, ul, vl, 1, ath, rep) / vl), fhi) - 1.0
                gL = f_dn(sdn_(Nfun(th, uh, vh, -1, ath, rep) / vh), flo) - 1.0
                sU += W * gU
                sL += W * gL
                sA += W * (abs(gU) + abs(gL))
        aU[ii] = sU
        aL[ii] = sL
        aA[ii] = sA
    return aU.sum(), aL.sum(), aA.sum()


@njit(parallel=True, cache=True, nogil=True)
def k2(M, wl, wq, dtu, ia, ib, ja, jb, cu, typ, ath, rep, eps, rp, the_dn, the_up, Flo, Fhi):
    """Two-variable integrals, integrand non-decreasing in t and u (upper sum at upper corners):
       typ 0: F(s)-1, s = (N(t,u,eps)+eps)/eps, du/u     typ 1: F(s)-1, s = (theta_eps-t-u)/eps, du/u
       typ 2: F(s),   s = (phi(t)-u)/rp, du/u            typ 3: F(s), s = (phi(t)-u)/u, du/u^2
       typ 4: F(s)-1, s = (phi(t)-u)/u, du/u^2.          Returns (U, L, sum|.|, min s_dn seen)."""
    n = ib - ia
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    smin = np.full(n, 1e300)
    for ii in prange(n):
        i = ia + ii
        tl = M[i]
        th = M[i + 1]
        jhi = min(jb, i + 1) if cu else jb
        sU = 0.0
        sL = 0.0
        sA = 0.0
        sm = 1e300
        for j in range(ja, jhi):
            ul = M[j]
            uh = M[j + 1]
            if typ <= 2:
                W = dtu[i] if (cu and j == i) else wl[i] * wl[j]
            else:
                W = wl[i] * wq[j]
            if typ == 0:
                s_dn = sdn_((Nfun(th, uh, eps, -1, ath, rep) + eps) / eps)
                s_up = sup_((Nfun(tl, ul, eps, 1, ath, rep) + eps) / eps)
            elif typ == 1:
                s_dn = sdn_((the_dn - th - uh) / eps)
                s_up = sup_((the_up - tl - ul) / eps)
            elif typ == 2:
                s_dn = sdn_((phi(th, ath) - 1e-13 - uh) / rp)
                s_up = sup_((phi(tl, ath) + 1e-13 - ul) / rp)
            else:
                s_dn = sdn_((phi(th, ath) - 1e-13 - uh) / uh)
                s_up = sup_((phi(tl, ath) + 1e-13 - ul) / ul)
            sm = min(sm, s_dn)
            gU = F_up(s_dn, Fhi)
            gL = F_dn(s_up, Flo)
            if typ == 0 or typ == 1 or typ == 4:
                gU -= 1.0
                gL -= 1.0
            sU += W * gU
            sL += W * gL
            sA += W * (abs(gU) + abs(gL))
        aU[ii] = sU
        aL[ii] = sL
        aA[ii] = sA
        smin[ii] = sm
    return aU.sum(), aL.sum(), aA.sum(), smin.min()


@njit(parallel=True, cache=True, nogil=True)
def k1(M, wl, ia, ib, typ, ath, rep, eps, flo, fhi):
    """int (f(s)-1) dt/t, non-increasing in t: typ 0 s = (N(t,eps,eps)+2eps)/eps; typ 1 s = phi(t)/eps."""
    n = ib - ia
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    for ii in prange(n):
        i = ia + ii
        if typ == 0:
            s_up = sup_((Nfun(M[i], eps, eps, 1, ath, rep) + 2.0 * eps) / eps)
            s_dn = sdn_((Nfun(M[i + 1], eps, eps, -1, ath, rep) + 2.0 * eps) / eps)
        else:
            s_up = sup_((phi(M[i], ath) + 1e-13) / eps)
            s_dn = sdn_((phi(M[i + 1], ath) - 1e-13) / eps)
        gU = f_up(s_up, fhi) - 1.0
        gL = f_dn(s_dn, flo) - 1.0
        aU[ii] = wl[i] * gU
        aL[ii] = wl[i] * gL
        aA[ii] = wl[i] * (abs(gU) + abs(gL))
    return aU.sum(), aL.sum(), aA.sum()


# ---------------------------------------------------------------- (b) omega
@njit(cache=True, nogil=True)
def build_omega(wf_exp, wc_exp, wmax):
    NW = 1 << wf_exp
    h = 1.0 / NW
    nf = (wmax - 1) * NW                     # fine cells on [1, wmax]
    cmx = np.empty(nf)
    cmn = np.empty(nf)
    Chi = np.zeros(nf + 1)                   # C(1 + m h) = int_1^{1+mh} omega
    Clo = np.zeros(nf + 1)
    PR = 1e-14
    for m in range(nf):
        a = 1.0 + m * h
        b = a + h
        if b <= 2.0:
            mx = 1.0 / a * (1.0 + PR)
            mn = 1.0 / b * (1.0 - PR)
        elif b <= 3.0:
            ga = (1.0 + math.log(a - 1.0)) / a
            gb = (1.0 + math.log(b - 1.0)) / b
            mx = (max(ga, gb) + 0.125 * h) * (1.0 + PR)
            mn = (min(ga, gb) - 0.125 * h) * (1.0 - PR)
        else:
            # u omega(u) = 1 + C(u-1), C increasing; C(b-1) at index m+1-NW, C(a-1) at index m-NW
            mx = (1.0 + Chi[m + 1 - NW] + 1e-13) / a * (1.0 + PR)
            mn = (1.0 + Clo[m - NW] - 1e-13) / b * (1.0 - PR)
        cmx[m] = mx
        cmn[m] = mn
        Chi[m + 1] = Chi[m] + h * mx
        Clo[m + 1] = Clo[m] + h * mn
    # coarse cells of width 2^-wc on [0, wmax]
    NC = 1 << wc_exp
    nc = wmax * NC
    omx = np.zeros(nc)
    omn = np.zeros(nc)
    per = NW // NC
    for c in range(NC, nc):
        m0 = (c - NC) * per
        mx = 0.0
        mn = 1e300
        for q in range(per):
            mx = max(mx, cmx[m0 + q])
            mn = min(mn, cmn[m0 + q])
        omx[c] = mx
        omn[c] = mn
    return omx, omn, cmx, cmn


@njit(cache=True, nogil=True, inline="always")
def om_range(a, b, omx, omn, below):
    """(max, min) of omega over [a, b], with omega = below on (-inf, 1) (below = 0, or 1 for Lichtman's tables)"""
    if b < 1.0:
        return below, below
    zero = a < 1.0
    aa = a if a > 1.0 else 1.0
    nc = omx.shape[0]
    c0 = int(aa * INV_HW)
    big = b >= W_MAX
    c1 = nc - 1 if big else int(b * INV_HW)
    mx = 0.0
    mn = 1e300
    for c in range(c0, c1 + 1):
        if omx[c] > mx:
            mx = omx[c]
        if omn[c] < mn:
            mn = omn[c]
    if big:
        mx = max(mx, OMEGA_SUP)
        mn = min(mn, 0.5)
    if zero:
        mn = min(mn, below)
        mx = max(mx, below)
    return mx, mn


@njit(cache=True, nogil=True, inline="always")
def arg_range(S_lo, S_hi, y_lo, y_hi):
    """range of (1 - S)/y over S in [S_lo,S_hi], y in [y_lo,y_hi] (y > 0)"""
    nlo = 1.0 - S_hi
    nhi = 1.0 - S_lo
    amax = nhi / y_lo if nhi >= 0.0 else nhi / y_hi
    amin = nlo / y_hi if nlo >= 0.0 else nlo / y_lo
    return sdn_(amin), sup_(amax)


@njit(parallel=True, cache=True, nogil=True)
def kI3(G, gl, gq, a0, b0, a1, b1, a2, b2, omx, omn, below):
    """I_n, k = 3: int omega((1-t-u-v)/u) dt du dv/(t u^2 v) over ordered boxes t <= u <= v."""
    n = b0 - a0
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    for ii in prange(n):
        i = a0 + ii
        sU = 0.0
        sL = 0.0
        sA = 0.0
        for j in range(max(a1, i), b1):
            for l in range(max(a2, j), b2):
                W = gl[i] * gq[j] * gl[l]
                lo, hi = arg_range(G[i] + G[j] + G[l], G[i + 1] + G[j + 1] + G[l + 1], G[j], G[j + 1])
                mx, mn = om_range(lo, hi, omx, omn, below)
                sU += W * mx
                if i != j and j != l:
                    sL += W * mn
                sA += W * (mx + mn)
        aU[ii] = sU
        aL[ii] = sL
        aA[ii] = sA
    return aU.sum(), aL.sum(), aA.sum()


@njit(parallel=True, cache=True, nogil=True)
def kI4(G, gl, gq, a0, b0, a1, b1, a2, b2, a3, b3, omx, omn, below):
    """I_n, k = 4: int omega((1-t-u-v-w)/v) dt du dv dw/(t u v^2 w) over ordered boxes."""
    n = b0 - a0
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    for ii in prange(n):
        i = a0 + ii
        sU = 0.0
        sL = 0.0
        sA = 0.0
        for j in range(max(a1, i), b1):
            for l in range(max(a2, j), b2):
                for m in range(max(a3, l), b3):
                    W = gl[i] * gl[j] * gq[l] * gl[m]
                    lo, hi = arg_range(G[i] + G[j] + G[l] + G[m], G[i + 1] + G[j + 1] + G[l + 1] + G[m + 1],
                                       G[l], G[l + 1])
                    mx, mn = om_range(lo, hi, omx, omn, below)
                    sU += W * mx
                    if i != j and j != l and l != m:
                        sL += W * mn
                    sA += W * (mx + mn)
        aU[ii] = sU
        aL[ii] = sL
        aA[ii] = sA
    return aU.sum(), aL.sum(), aA.sum()


@njit(parallel=True, cache=True, nogil=True)
def kJ4(G, gl, a0, b0, a1, b1, a2, b2, lo4, hi4):
    """J_n, k = 4: int 1[z in (max(lo4, x3), hi4)] dx1 dx2 dx3/(x1 x2 x3 z), z = 1 - x1 - x2 - x3, ordered boxes."""
    n = b0 - a0
    aU = np.zeros(n)
    aL = np.zeros(n)
    aA = np.zeros(n)
    for ii in prange(n):
        i = a0 + ii
        sU = 0.0
        sL = 0.0
        sA = 0.0
        for j in range(max(a1, i), b1):
            for l in range(max(a2, j), b2):
                W = gl[i] * gl[j] * gl[l]
                zlo = sdn_(1.0 - (G[i + 1] + G[j + 1] + G[l + 1]))
                zhi = sup_(1.0 - (G[i] + G[j] + G[l]))
                false_ = zhi <= max(lo4, G[l]) or zlo >= hi4
                if false_:
                    continue
                true_ = zlo > max(lo4, G[l + 1]) and zhi < hi4 and i != j and j != l
                u = W / zlo
                sU += u
                if true_:
                    sL += W / zhi
                sA += u + W / zhi
        aU[ii] = sU
        aL[ii] = sL
        aA[ii] = sA
    return aU.sum(), aL.sum(), aA.sum()


# ---------------------------------------------------------------- grids and weights
def make_grid(bps, coarse_below, dc, df):
    """log-uniform nodes on each segment between consecutive breakpoints; returns nodes and breakpoint indices"""
    parts = [np.array([bps[0]])]
    idx = {bps[0]: 0}
    for a, b in zip(bps[:-1], bps[1:]):
        d = dc if b <= coarse_below else df
        n = max(1, int(math.ceil(math.log(b / a) / d)))
        seg = np.exp(np.linspace(math.log(a), math.log(b), n + 1))
        seg[0], seg[-1] = a, b
        parts.append(seg[1:])
        idx[b] = idx[a] + n
    M = np.concatenate(parts)
    assert np.all(np.diff(M) > 0)
    return M, idx


def check_spacing(M, delta, kind):
    """actual float cells [a, b]: a < b <= 2a (so b - a is exact) and delta <= (b - a)/a <= 1/16 exactly"""
    a, b = M[:-1], M[1:]
    if not (np.all(a > 0) and np.all(b > a) and np.all(b <= 2.0 * a)):
        raise CheckFail("grid %s: a cell violates 0 < a < b <= 2a" % kind)
    q = (b - a) / a
    qmin, qmax = float(q.min()), float(q.max())
    STATS["q_min_" + kind] = min(STATS["q_min_" + kind], qmin)
    STATS["q_max"] = max(STATS["q_max"], qmax)
    STATS["ngrids"] += 1
    if not (qmin >= delta * PUP and qmax <= QMAX * PDN):
        raise CheckFail("grid %s: (b-a)/a in [%.6e, %.6e], needs [%.4e, %.4e]" % (kind, qmin, qmax, delta, QMAX))


def series_enclosed(x, k0, k1):
    """sum_{k0<=k<=k1} (-1)^(k-k0) x^k / k! by repeated multiplication (plain value), and an enclosure of the full
       series sum_{k>=k0} (-1)^(k-k0) x^k / k! for the float x in (0, 1/16]: outward factor after every * and /,
       summation pad 64 u sum|terms|, truncation by the first omitted term (alternating, decreasing)."""
    p = x.copy()
    ph = x.copy()
    pl = x.copy()
    val = np.zeros_like(x)
    hi = np.zeros_like(x)
    lo = np.zeros_like(x)
    ab = np.zeros_like(x)
    tail = None
    for k in range(2, k1 + 2):                   # loop over the exponents only
        fk = math.factorial(k)
        assert fk < 2 ** 53
        fk = float(fk)                           # exact
        p = p * x
        ph = (ph * x) * PUP
        pl = (pl * x) * PDN
        if k < k0:
            continue
        th = (ph / fk) * PUP                     # >= x^k / k!
        tl = (pl / fk) * PDN                     # <= x^k / k!
        if k == k1 + 1:
            tail = th
            break
        t = p / fk
        if (k - k0) % 2 == 0:
            val = val + t
            hi = hi + th
            lo = lo + tl
        else:
            val = val - t
            hi = hi - tl
            lo = lo - th
        ab = ab + th
    pad = 64.0 * U53 * ab + tail
    return val, lo - pad, hi + pad


def weights(M, delta=DELTA_G, kind="G"):
    check_spacing(M, delta, kind)
    a, b = M[:-1], M[1:]
    dl = np.log(b / a)                                   # int dt/t
    STATS["dl_min_" + kind] = min(STATS["dl_min_" + kind], float(dl.min()))
    STATS["dl_max_" + kind] = max(STATS["dl_max_" + kind], float(dl.max()))
    wq = -np.expm1(-dl) / a                              # int dv/v^2 = 1/a - 1/b
    dtu = 0.5 * dl * dl                                  # {u <= t} in one log-square
    assert np.all(dl < 0.1)
    ser2, lo2, hi2 = series_enclosed(dl, 2, 15)          # dl + expm1(-dl)
    ser3, lo3, hi3 = series_enclosed(dl, 3, 16)          # dl^2/2 - dl - expm1(-dl)
    for s, lo, hi, nm in ((ser2, lo2, hi2, "duv"), (ser3, lo3, hi3, "dtuv")):
        ok = np.all(lo > 0) and np.all(lo <= s) and np.all(s <= hi)
        w = float(((hi - lo) / lo).max())
        STATS["enc_width"] = max(STATS["enc_width"], w)
        if not (ok and w <= ENC_REL):
            raise CheckFail("weights %s: enclosure fails (inside %s, rel width %.2e)" % (nm, bool(ok), w))
    duv = ser2 / a
    dtuv = ser3 / a
    return dl, wq, dtu, duv, dtuv


# ---------------------------------------------------------------- one parameter point
class Enc:
    """running enclosure: value in [lo, hi], with the sum of |terms| for the summation pad"""

    def __init__(self):
        self.lo = 0.0
        self.hi = 0.0
        self.ab = 0.0

    def add(self, c, U, L, A=0.0):
        """add c * X with X in [L, U]"""
        if c >= 0:
            self.hi += c * U
            self.lo += c * L
        else:
            self.hi += c * L
            self.lo += c * U
        self.ab += abs(c) * (A + abs(U) + abs(L))

    def const(self, x):
        self.hi += x
        self.lo += x
        self.ab += abs(x)

    def out(self):
        p = SUMPAD * self.ab
        return self.lo - p, self.hi + p


def G_terms(P, al, rep, tabs):
    """enclosures of G_1, ..., G_8 and G(mu) of Section 7.3"""
    Flo, Fhi, flo, fhi = tabs
    rho, rp, t1, t2, t3, mu = (P[k] for k in ("rho", "rp", "t1", "t2", "t3", "mu"))
    eps = EPS
    ath = al * TH
    bps = sorted(set([eps, V0, rp, t1, mu, t2, t3, rho]))
    M, ix = make_grid(bps, V0, D_COARSE, D_FINE)
    wl, wq, dtu, duv, dtuv = weights(M)
    M2, ix2 = make_grid(bps, V0, D_COARSE, D_FINE2)
    wl2, wq2, dtu2, _, _ = weights(M2)
    smin = [1e300]
    rec = {}

    def I3(t0, t1_, u0, u1, v0, v1, cu, cv):
        check_rows((ix[u1] - ix[u0]) * (ix[v1] - ix[v0]), ix[t1_] - ix[t0], "k3")
        return k3(M, wl, wq, dtu, duv, dtuv, ix[t0], ix[t1_], ix[u0], ix[u1], ix[v0], ix[v1], cu, cv, ath, rep,
                  flo, fhi)

    the_up = Nfun(eps, eps, eps, 1, ath, rep) + 3 * eps
    the_dn = Nfun(eps, eps, eps, -1, ath, rep) + 3 * eps

    def I2(t0, t1_, u0, u1, cu, typ):
        check_rows(ix2[u1] - ix2[u0], ix2[t1_] - ix2[t0], "k2")
        U, L, A, sm = k2(M2, wl2, wq2, dtu2, ix2[t0], ix2[t1_], ix2[u0], ix2[u1], cu, typ, ath, rep, eps, rp,
                         the_dn, the_up, Flo, Fhi)
        smin[0] = min(smin[0], sm)
        return U, L, A

    def I1(t0, t1_, typ):
        check_rows(1, ix2[t1_] - ix2[t0], "k1")
        return k1(M2, wl2, ix2[t0], ix2[t1_], typ, ath, rep, eps, flo, fhi)

    T1U = (F_up(sdn_(the_dn / eps), Fhi) - 1.0) / eps
    T1L = (F_dn(sup_(the_up / eps), Flo) - 1.0) / eps

    def G_small(c):
        e = Enc()
        e.const(1.0 / c)
        e.add(1.0, T1U, T1L)
        e.add(-1.0 / eps, *I1(eps, c, 0))
        e.add(1.0 / eps, *I2(eps, c, eps, c, True, 0))
        e.add(-1.0, *I3(eps, c, eps, c, eps, c, True, True))
        return e

    def G_bar(c, G0e):
        e = Enc()
        e.lo, e.hi, e.ab = G0e.lo, G0e.hi, G0e.ab
        e.const(-math.log(c / mu) / rp)
        e.add(-1.0 / eps, *I1(mu, c, 1))
        e.add(1.0, *I2(mu, c, eps, rp, False, 4))
        return e

    G0 = Enc()
    G0.const(-math.log(mu / rp) / rp)
    G0.add(-1.0 / eps, *I1(rp, mu, 0))
    G0.add(1.0 / eps, *I2(rp, mu, eps, rp, False, 0))
    G0.add(-1.0, *I3(rp, mu, eps, rp, eps, rp, False, True))
    Gs_rp, Gs_t1, Gs_mu = G_small(rp), G_small(t1), G_small(mu)
    G1 = Enc()
    for g, c in ((Gs_rp, 4.0), (Gs_t1, 1.0)):
        G1.lo += c * g.lo
        G1.hi += c * g.hi
        G1.ab += c * g.ab
    G2, G3, G4 = G_bar(rho, G0), G_bar(t2, G0), G_bar(t3, G0)
    G5 = Enc()
    lmr = math.log(mu / rp)
    G5.const(0.5 * (lmr * lmr) / rp)
    G5.add(1.0 / rp, *I2(mu, t2, rp, t2, True, 2))
    G5.add(1.0 / eps, *I2(rp, mu, rp, mu, True, 0))
    G5.add(-1.0, *I3(rp, mu, rp, mu, eps, rp, True, False))
    G6 = Enc()
    G6.add(1.0 / rp, *I2(t2, t3, rp, t1, False, 2))
    G7 = Enc()
    G7.const(math.log(t1 / rp) / rp - 1.0 / rp + 1.0 / t1)
    G7.add(1.0 / eps, *I2(rp, t1, rp, t1, True, 1))
    G7.add(-1.0, *I3(rp, t1, rp, t1, eps, t1, True, True))
    G8 = Enc()
    G8.const(math.log(mu / t1) * (1.0 / rp - 1.0 / t1))
    G8.add(1.0, *I2(mu, t2, rp, t1, False, 3))
    G8.add(1.0 / eps, *I2(t1, mu, rp, t1, False, 0))
    G8.add(-1.0, *I3(t1, mu, rp, t1, eps, t1, False, True))
    Gs = [G1, G2, G3, G4, G5, G6, G7, G8]
    rec["G"] = [g.out() for g in Gs]
    rec["Gmu"] = Gs_mu.out()
    tot = Enc()
    for g in Gs:
        tot.lo += g.lo
        tot.hi += g.hi
        tot.ab += g.ab
    rec["sumG"] = tot.out()
    rec["smin_F"] = smin[0]
    rec["ncells"] = len(M) - 1
    return rec


# ---------------------------------------------------------------- I_n and J_n
def domains(P):
    rho, rp, t1, t2, t3 = P["rho"], P["rp"], P["t1"], P["t2"], P["t3"]
    return {
        9: ([t1, t1, t1], [t3, t3, t3]),
        10: ([t1, t1, t2], [t2, t2, rho]),
        11: ([t1, t2, t2], [t2, t3, t3]),
        12: ([rp, rp, t3], [t1, t1, rho]),
        13: ([rp, t1, t2], [t1, t2, rho]),
        14: ([rp, t2, t2], [t1, rho, rho]),
        15: ([t1, t2, t3], [t2, t3, rho]),
        16: ([t2] * 4, [t3] * 4),
        17: ([t2, t2, t2, t3], [t3, t3, t3, rho]),
        18: ([t2, t2, t3, t3], [t3, t3, rho, rho]),
        19: ([t1, t3, t3, t3], [t2, rho, rho, rho]),
        20: ([t2, t3, t3, t3, t3], [t3, rho, rho, rho, rho]),
        21: ([t3] * 6, [rho] * 6),
    }


def empty_omega(lo):
    """exact: omega((1-S)/x_{k-1}) = 0 on the open ordered domain if sum(ol) + ol[k-2] >= 1"""
    ol, prev = [], Fr(-1)
    for v in lo:
        prev = max(Fr(v), prev)
        ol.append(prev)
    return sum(ol) + ol[-2] >= 1, ol


def empty_J(lo):
    k = len(lo)
    _, ol = empty_omega(lo)
    return sum(ol[:k - 1]) + max(Fr(lo[k - 1]), ol[k - 2]) >= 1


def all_I(P, om, lichtman=False):
    """enclosures of I_n + J_n, 9 <= n <= 21 (lichtman=True: I_n with omega = 1 on (-inf,1), no J_n)"""
    omx, omn = om
    rho, rp, t1, t2, t3 = P["rho"], P["rp"], P["t1"], P["t2"], P["t3"]
    below = 1.0 if lichtman else 0.0
    out = {}
    for n, (lo, hi) in domains(P).items():
        k = len(lo)
        e_om = False if lichtman else empty_omega(lo)[0]
        e_J = True if lichtman else (empty_J(lo) if k >= 4 else True)
        d = D_I3 if k == 3 else D_I4
        G, ix = make_grid(sorted(set([rp, t1, t2, t3, rho])), -1.0, d, d)
        gl, gq, _, _, _ = weights(G, DELTA_I, "I")
        a = [ix[x] for x in lo]
        b = [ix[x] for x in hi]
        U = L = A = 0.0
        if not e_om:
            if k == 3:
                check_rows((b[1] - a[1]) * (b[2] - a[2]), b[0] - a[0], "kI3")
                U, L, A = kI3(G, gl, gq, a[0], b[0], a[1], b[1], a[2], b[2], omx, omn, below)
            elif k == 4:
                check_rows((b[1] - a[1]) * (b[2] - a[2]) * (b[3] - a[3]), b[0] - a[0], "kI4")
                U, L, A = kI4(G, gl, gq, a[0], b[0], a[1], b[1], a[2], b[2], a[3], b[3], omx, omn, below)
            else:                      # crude: omega <= 1, no ordering
                U = float(np.prod([math.log(h_ / l_) if i != k - 2 else 1 / l_ - 1 / h_
                                   for i, (l_, h_) in enumerate(zip(lo, hi))]))
                L, A = 0.0, U
        JU = JL = JA = 0.0
        if not e_J:
            if k == 4:
                check_rows((b[1] - a[1]) * (b[2] - a[2]), b[0] - a[0], "kJ4")
                JU, JL, JA = kJ4(G, gl, a[0], b[0], a[1], b[1], a[2], b[2], lo[3], hi[3])
            else:
                JU = float(np.prod([math.log(h_ / l_) for l_, h_ in zip(lo[:-1], hi[:-1])])) / (1 - sum(hi[:-1]))
                JL, JA = 0.0, JU
        p = SUMPAD * (A + JA)
        out[n] = dict(lo=L + JL - p, hi=U + JU + p, empty_omega=bool(e_om), empty_J=bool(e_J),
                      crude=(k >= 5 and not (e_om and e_J)))
    return out


# ---------------------------------------------------------------- admissibility (exact)
def mu_alpha_fr(al):
    th = Fr(7, 32)
    return min((1 - th) / (4 - 3 * th), (1 - al * th) / 4)


def admissible(P, al_fr):
    rho, rp, t1, t2, t3, mu = (Fr(P[k]) for k in ("rho", "rp", "t1", "t2", "t3", "mu"))
    return (Fr(1, 10) <= rp <= t1 < mu <= t2 < t3 <= rho <= Fr(3, 10) and mu <= mu_alpha_fr(al_fr)
            and 0 < Fr(EPS) <= Fr(1, 10))


def tstar(ath):
    """T_alpha by bisection on keep() (the strict side)"""
    lo, hi = 0.0, 1.0 / 3.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if keep(mid, ath, -1):
            lo = mid
        else:
            hi = mid
    return lo


def c1_point(P, al, rep, tabs, om):
    g = G_terms(P, al, rep, tabs)
    I = all_I(P, om)
    sI_lo = sum(v["lo"] for v in I.values())
    sI_hi = sum(v["hi"] for v in I.values())
    sG_lo, sG_hi = g["sumG"]
    gm_lo, gm_hi = g["Gmu"]
    assert gm_lo > 0 and sI_lo >= 0
    tot_hi = sG_hi + gm_hi * sI_hi
    tot_lo = sG_lo + gm_lo * sI_lo
    tot_hi += 1e-12 * abs(tot_hi)
    tot_lo -= 1e-12 * abs(tot_lo)
    c_up = 2 * tot_hi / FIVE_EG_LO * (1 + 1e-15)
    c_dn = 2 * tot_lo / FIVE_EG_HI * (1 - 1e-15)
    return dict(C1_dn=c_dn, C1_up=c_up, sumI=(sI_lo, sI_hi), I=I, **g)


# ---------------------------------------------------------------- exact decimal displays
def up_str(x, d=6):
    """decimal string of x rounded up to d places"""
    q = Fr(x)
    s = math.ceil(q * 10 ** d)
    return "%d.%0*d" % (s // 10 ** d, d, s % 10 ** d)


def dn_str(x, d=6):
    q = Fr(x)
    s = math.floor(q * 10 ** d)
    return "%d.%0*d" % (s // 10 ** d, d, s % 10 ** d)


def near_str(x, d=6):
    """decimal string of x rounded to nearest at d places"""
    q = Fr(x) * 10 ** d
    s = math.floor(q + Fr(1, 2))
    return "%d.%0*d" % (s // 10 ** d, d, s % 10 ** d)


def unit(s):
    """one unit of the last printed digit of a table entry"""
    s = s.replace("<=", "").strip()
    if "e" in s:
        mant, ex = s.split("e")
        dec = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(ex) - dec)
    return 10.0 ** (-len(s.split(".")[1]))


# ---------------------------------------------------------------- main
LINES = []


def out(s=""):
    print(s, flush=True)
    LINES.append(s)


def write(base, res):
    with open(os.path.join(RESDIR, base + ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(LINES) + "\n")
    with open(os.path.join(RESDIR, base + ".json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)


def tables():
    Flo, Fhi, flo, fhi = build_Ff(EG2_LO, EG2_HI, L3_LO, L3_HI, NF_EXP, ST_EXP, S_MAX)
    omx, omn, cmx, cmn = build_omega(WF_EXP, WC_EXP, W_MAX)
    return (Flo, Fhi, flo, fhi), (omx, omn), (cmx, cmn)


def load_points():
    data = json.load(open(PARAMS, encoding="utf-8"))
    if data["eps_B"] != EPS or data["theta"] != "7/32":
        raise CheckFail("parameter file: eps_B or theta differ from the script")
    pts = []
    for s in data["sets"]:
        pts.append(dict(label=s["alpha"], alpha_fr=Fr(s["alpha"]), al=s["alpha_double"], P=s["P"]))
        err = abs(Fr(s["alpha_double"]) - Fr(s["alpha"]))
        STATS["alpha_err"] = max(STATS.get("alpha_err", 0.0), float(err))
        if float(Fr(s["alpha"])) != s["alpha_double"] or err >= Fr(1, 10 ** 16):
            raise CheckFail("alpha %s: the stored double is not the nearest double within 1e-16" % s["alpha"])
    a1 = data["alpha1"]
    src = [s for s in data["sets"] if s["alpha"] == a1["P_from"]][0]
    if not Fr(a1["alpha_double"]) >= Fr(a1["alpha"]):
        raise CheckFail("alpha_1 double below alpha_1")
    pts.append(dict(label=a1["alpha"], alpha_fr=Fr(a1["alpha"]), al=a1["alpha_double"], P=src["P"]))
    return data, pts


def main_compare():
    """Lichtman's level (without the second w-branch) at the same points, against the levels of the paper"""
    t0 = time.time()
    out("profile_certificate.py --compare: Lichtman's level against the level functions (4)-(6), theta = 7/32;"
        " numba threads %d" % numba.get_num_threads())
    mine = json.load(open(os.path.join(RESDIR, "profile_certificate.json"), encoding="utf-8"))
    tabs, om, _ = tables()
    _, pts = load_points()
    rows = []
    for pt, m in zip(pts, mine["points"]):
        assert m["alpha"] == pt["label"]
        r = c1_point(pt["P"], pt["al"], 0, tabs, om)
        du, dd = m["C1_up"] - r["C1_up"], m["C1_dn"] - r["C1_dn"]
        out("alpha=%-8s Lichtman's level: C1 in [%.12f, %.12f]; ours minus his: up %+.3e, dn %+.3e%s  [%.0fs]" % (
            pt["label"], r["C1_dn"], r["C1_up"], du, dd, "  (identical)" if du == 0.0 and dd == 0.0 else "",
            time.time() - t0))
        rows.append(dict(alpha=pt["label"], C1_dn=r["C1_dn"], C1_up=r["C1_up"], diff_up=du, diff_dn=dd))
        if du < -1e-12:          # a lower level cannot give a smaller value; last-bit noise of the sums is allowed
            raise CheckFail("a lower level gave a smaller upper end at alpha %s" % pt["label"])
    prof = rows[:20]
    big = max(prof, key=lambda r: r["diff_up"])
    late = max(r["diff_up"] for r, pt in zip(prof, pts) if pt["alpha_fr"] >= Fr(7, 10))
    same = [r["alpha"] for r in rows if r["diff_up"] == 0.0 and r["diff_dn"] == 0.0]
    out("largest increase of the upper end over the profile: %.3e at alpha = %s; largest for alpha >= 0.7: %.3e" % (
        big["diff_up"], big["alpha"], late))
    out("points where both ends are identical: %s" % same)
    low = min(r["diff_up"] for r in rows)
    out("smallest difference of the upper ends: %.3e (floating-point noise of the box sums if negative; "
        "allowed down to -1e-12)" % low)
    res = dict(rows=rows, max_increase=big["diff_up"], max_increase_alpha=big["alpha"], max_increase_ge_07=late,
               identical=same, min_diff_up=low)
    out("elapsed %.1f s" % (time.time() - t0))
    write("profile_compare", res)
    return 0


def main():
    t0 = time.time()
    res = {}
    out("profile_certificate.py: Section 10 (Proposition 10.2, Tables 1 and 2); numba threads %d" %
        numba.get_num_threads())
    tabs, om, (cmx, cmn) = tables()
    Flo, Fhi, flo, fhi = tabs
    out("tables of F, f and omega built (%.1f s)" % (time.time() - t0))

    # ---------------- table controls against quadrature
    mpmath.mp.dps = 30
    eg = mpmath.exp(mpmath.euler)
    F4 = float(2 * eg / 4 * (1 + mpmath.quad(lambda t: mpmath.log(t - 1) / t, [2, 3])))
    f5 = float(2 * eg / 5 * (mpmath.log(4) + mpmath.quad(
        lambda t: mpmath.quad(lambda u: mpmath.log(u - 1) / u, [2, t - 1]) / t, [3, 4])))
    om35 = float((1 + mpmath.log(2) + mpmath.quad(lambda t: (1 + mpmath.log(t - 1)) / t, [2, 2.5])) / 3.5)
    mpmath.mp.dps = 40
    i4, i5 = int(4 * INV_HST), int(5 * INV_HST)
    m35 = int((3.5 - 1.0) * (1 << WF_EXP))
    o_lo, o_hi = min(cmn[m35 - 1], cmn[m35]), max(cmx[m35 - 1], cmx[m35])
    ok_tab = [Flo[i4] <= F4 <= Fhi[i4] and Fhi[i4] - Flo[i4] < 1e-5,
              flo[i5] <= f5 <= fhi[i5] and fhi[i5] - flo[i5] < 1e-5,
              Fhi[-1] - 1 < 1e-5 and 1 - flo[-1] < 1e-5,
              o_lo <= om35 <= o_hi,
              float(cmx[(1 << WF_EXP):].max()) <= OMEGA_SUP]
    out("F(4) = %.12f (quadrature) in [%.12f, %.12f]: %s" % (F4, Flo[i4], Fhi[i4], ok_tab[0]))
    out("f(5) = %.12f (quadrature) in [%.12f, %.12f]: %s" % (f5, flo[i5], fhi[i5], ok_tab[1]))
    out("F_hi(32) - 1 = %.2e, 1 - f_lo(32) = %.2e: %s" % (Fhi[-1] - 1, 1 - flo[-1], ok_tab[2]))
    out("omega(3.5) = %.12f (quadrature) in [%.12f, %.12f]: %s; max of omega on [2, 8] <= %.6f <= %.4f: %s" % (
        om35, o_lo, o_hi, ok_tab[3], float(cmx[(1 << WF_EXP):].max()), OMEGA_SUP, ok_tab[4]))
    res["table_controls"] = dict(F4=[F4, Flo[i4], Fhi[i4]], f5=[f5, flo[i5], fhi[i5]], om35=[om35, o_lo, o_hi],
                                 ok=all(ok_tab))
    if not all(ok_tab):
        raise CheckFail("table controls")

    # ---------------- the 21 enclosures
    data, pts = load_points()
    rows = []
    for pt in pts:
        P, al = pt["P"], pt["al"]
        r = c1_point(P, al, 1, tabs, om)
        adm = admissible(P, pt["alpha_fr"])
        ts = tstar(al * TH)
        tmarg = ts - P["rho"]
        ok = adm and r["smin_F"] > 0 and keep(P["rho"], al * TH, -1)
        out("alpha=%-8s C1 in [%.12f, %.12f]  sumG [%.6f, %.6f]  G(mu) [%.6f, %.6f]  sum(I+J) [%.7f, %.7f]  "
            "min arg F %.3f  T_alpha - rho %.4f  admissible %s  [%.0fs]" % (
                pt["label"], r["C1_dn"], r["C1_up"], *r["sumG"], *r["Gmu"], *r["sumI"], r["smin_F"], tmarg, ok,
                time.time() - t0))
        if not ok:
            raise CheckFail("alpha %s: admissibility, positivity or rho < T_alpha fails" % pt["label"])
        rows.append(dict(alpha=pt["label"], alpha_double=al, P=P, C1_dn=r["C1_dn"], C1_up=r["C1_up"],
                         sumG=list(r["sumG"]), Gmu=list(r["Gmu"]), G=[list(x) for x in r["G"]],
                         sumI=list(r["sumI"]), I={str(n): [v["lo"], v["hi"]] for n, v in r["I"].items()},
                         min_arg_F=r["smin_F"], T_alpha=ts, T_alpha_minus_rho=tmarg))
    res["points"] = rows
    S = STATS
    out("grids: %d checked; G-grids (b-a)/a >= %.6e, I-grids (b-a)/a >= %.6e, max (b-a)/a %.6e <= 1/16; "
        "diagonal-weight enclosures of relative width <= %.3e; max row length + rows %d < %d" % (
            S["ngrids"], S["q_min_G"], S["q_min_I"], S["q_max"], S["enc_width"], S["rows_max"], ROWMAX))
    out("alpha_i = i/20 evaluated at the nearest doubles: largest |double - i/20| = %.3e < 1e-16" % S["alpha_err"])
    res["arithmetic_checks"] = dict(STATS)

    # ---------------- averages (exact rationals of the stored doubles)
    ups = [Fr(r["C1_up"]) for r in rows[:20]]
    cbar = sum(ups[i] * Fr(2 * i + 1, 400) for i in range(20))
    a1 = Fr(183, 200)
    cbar2 = Fr(rows[20]["C1_up"]) * a1 ** 2 + ups[19] * (1 - a1 ** 2)
    xs = [Fr(0)] + [min(Fr(1), Fr(100 * i, 1999)) for i in range(1, 21)]
    cbarw = sum(ups[i - 1] * (xs[i] ** 2 - xs[i - 1] ** 2) for i in range(1, 21))
    capw = Fr(CAPS["Cbar_w"])
    beta = capw / 2 + Fr(3, 10 ** 4)
    out("")
    out("Cbar     = %.15f  (exact average of the stored upper ends), <= %s: %s; <= %s: %s" % (
        float(cbar), CAPS["Cbar"], cbar <= Fr(CAPS["Cbar"]), CAPS["Cbar6"], cbar <= Fr(CAPS["Cbar6"])))
    out("Cbar^(2) = %.15f, <= %s: %s" % (float(cbar2), CAPS["Cbar2"], cbar2 <= Fr(CAPS["Cbar2"])))
    out("Cbar^(w) = %.15f, <= %s: %s;  beta_bar <= %s/2 + 0.0003 = %s <= %s: %s" % (
        float(cbarw), CAPS["Cbar_w"], cbarw <= capw, CAPS["Cbar_w"], up_str(beta, 9), CAPS["beta_bar"],
        beta <= Fr(CAPS["beta_bar"])))
    caps_ok = (cbar <= Fr(CAPS["Cbar"]) and cbar2 <= Fr(CAPS["Cbar2"]) and cbarw <= capw
               and beta <= Fr(CAPS["beta_bar"]))
    res["averages"] = dict(Cbar=str(cbar), Cbar_float=float(cbar), Cbar2=str(cbar2), Cbar2_float=float(cbar2),
                           Cbar_w=str(cbarw), Cbar_w_float=float(cbarw), caps=CAPS, caps_hold=caps_ok)

    # ---------------- the printed tables against the computation
    t1_ok = all((dn_str(rows[i - 1]["C1_dn"]), up_str(rows[i - 1]["C1_up"])) == TABLE1[i] for i in range(1, 21))
    a1_ok = (dn_str(rows[20]["C1_dn"]), up_str(rows[20]["C1_up"])) == ALPHA1_PRINTED
    keys = ("rp", "t1", "mu", "t2", "t3", "rho")
    t2rows = [[r["alpha"]] + [near_str(r["P"][k]) for k in keys] for r in rows[:20]]
    tm = min(r["T_alpha_minus_rho"] for r in rows)
    tm_ok = Fr(tm) >= Fr(T_MARGIN_PRINTED)
    out("Table 1 (lower ends rounded down, upper ends rounded up) equals the printed table: %s" % t1_ok)
    out("alpha_1 = 183/200: [%s, %s] equals the printed [%s, %s]: %s" % (
        dn_str(rows[20]["C1_dn"]), up_str(rows[20]["C1_up"]), *ALPHA1_PRINTED, a1_ok))
    out("Table 2, the parameter sets rounded to six decimals (alpha, rho', tau_1, mu, tau_2, tau_3, rho):")
    for t in t2rows:
        out("   " + "  ".join(t))
    out("smallest T_alpha - rho = %.6f >= %s: %s" % (tm, T_MARGIN_PRINTED, tm_ok))
    res["printed"] = dict(table1=t1_ok, alpha1=a1_ok, table2=t2rows, T_margin=tm, T_margin_ok=tm_ok)
    if not (caps_ok and t1_ok and a1_ok and tm_ok):
        raise CheckFail("a printed number does not follow from the computation")

    # ---------------- Lichtman's tables of I_n (control) and the change of his totals
    out("")
    lic = {}
    for key, P in LIC_SETS.items():
        IL = all_I(P, om, lichtman=True)
        IT = all_I(P, om)
        tab, sp = LIC_TABLES[key]
        good = True
        for n, s in tab.items():
            pr = float(s.replace("<=", ""))
            tol = max(1e-3 * abs(pr), unit(s))
            lo, hi = IL[n]["lo"], IL[n]["hi"]
            g = lo - tol <= pr if s.startswith("<=") else (lo - tol <= pr <= hi + tol)
            good &= g
            if not g:
                out("   %s I_%d enclosure [%.7g, %.7g], printed %s: OFF" % (key, n, lo, hi, s))
        sl = sum(v["lo"] for v in IL.values())
        sh = sum(v["hi"] for v in IL.values())
        stol = sum(unit(s) for s in tab.values()) + unit(sp)
        gs = sl - stol <= float(sp) <= sh + stol
        tl = sum(v["lo"] for v in IT.values())
        th = sum(v["hi"] for v in IT.values())
        out("%s Lichtman's convention: sum I_n in [%.7f, %.7f], printed %s; entries %s, sum %s;  "
            "sum (I_n + J_n) in [%.7f, %.7f]" % (key, sl, sh, sp, "agree" if good else "DISAGREE",
                                                  "agrees" if gs else "DISAGREES", tl, th))
        lic[key] = dict(lichtman={str(n): [v["lo"], v["hi"]] for n, v in IL.items()}, sum_lichtman=[sl, sh],
                        sum_true=[tl, th], entries_agree=bool(good), sum_agrees=bool(gs))
    for key, (al, mu, tot) in LIC_TOTALS.items():
        P = dict(LIC_SETS[key])
        P["mu"] = mu
        g = G_terms(P, al, 0, tabs)
        glo, ghi = g["Gmu"]
        dlo = lic[key]["sum_true"][0] - lic[key]["sum_lichtman"][1]
        dhi = lic[key]["sum_true"][1] - lic[key]["sum_lichtman"][0]
        prods = [glo * dlo, glo * dhi, ghi * dlo, ghi * dhi]
        slo, shi = min(prods) / FIVE_EG_LO, max(prods) / FIVE_EG_LO
        out("%s (alpha = %g, mu = %g): G(mu) in [%.6f, %.6f]; replacing I_n by I_n + J_n changes his total %s by "
            "an amount in [%+.3e, %+.3e]" % (key, al, mu, glo, ghi, tot, slo, shi))
        lic[key].update(Gmu=[glo, ghi], total_change=[slo, shi])
    res["lichtman_tables"] = lic
    lic_ok = all(v["entries_agree"] and v["sum_agrees"] for v in lic.values())
    res["valid"] = True
    out("")
    out("Lichtman's printed tables reproduced: %s" % lic_ok)
    out("elapsed %.1f s" % (time.time() - t0))
    out("certificate VALID")
    write("profile_certificate", res)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main_compare() if "--compare" in sys.argv[1:] else main())
    except CheckFail as e:
        out("CHECK FAILED: %s" % e)
        out("certificate NOT VALID")
        sys.exit(2)

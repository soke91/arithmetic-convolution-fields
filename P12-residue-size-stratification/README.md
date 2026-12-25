# P12-residue-size-stratification reproduction packet

Purpose: canonical working and public packet for `P12-residue-size-stratification.tex`.

Not in this file: ownership judgement or hashes; `PACKET.json` is authoritative for both.

This directory is self-contained for paper reading and evidence reproduction. It
contains 6 Python files and 15 committed result files. Files
under `code/` and `results/` are generated from the exact sources and hashes in
`PACKET.json`; do not edit those copies.

## Reproduce

**The paper.** `P12-residue-size-stratification.tex`, *Residue-size stratification of upper-bound sieve
constants, with applications to Linnik's problem, to Lucas numbers and to Romanov's constant* (59 pp.).
**It has not been refereed.** What it states (statement numbers as in the PDF):

* **Theorem 1.1, Proposition 1.2 (uniform level).** For `α ∈ (0, 1]` and an admissible parameter set `P`, the
  bound `#{p ≤ N : p + h prime} ≤ (C₁(α; P) + ε) C₀ N (log N)⁻² ∏_{p | h, p > 2} (p − 1)/(p − 2)` holds for all
  `0 < |h| < N^α` once `N ≥ N₀(α, P, ε)`; the threshold is ineffective. Under the floating-point model (F) of
  Section 10.2, `C₁(α_i; P_i)` lies in the intervals of Table 1 for `α_i = i/20`, the mean over differences of
  powers of two is `C̄₁ ≤ 6.645022`, and `C₁(1; P₁) ≤ 6.784973`.
* **Theorem C.** For `ℓ` odd and squarefree, the same bound with the constant `C₁(α; P)` for prime pairs
  `p₁ − p₂ = h`, `p₂ ≡ k (mod ℓ)`, and its average over the differences of powers of two (Theorem 9.5).
* **Corollary 1.3, Theorem 17.8.** Under (F), the lower density `d` of `{p + 2^a}` satisfies `d ≥ 0.127532`; also
  `d ≥ 0.129310` (with the bound of Kim and Sarnak at the archimedean place) and `d ≥ 0.119557` (with the classical
  per-class constant 8 and the paper's bound for the sum over the classes).
* **Theorem B.** Under Hypothesis (S) of Section 16 and (F): every sufficiently large positive integer is the sum
  of two primes and six Lucas numbers. Hypothesis (S) is a list of statements of Z.-W. Sun's preprint
  arXiv:2608.18197v1, used as printed.
* **Theorem E.** Under (F) and the arithmetic model (F1′): every sufficiently large even integer is the sum of two
  primes and five powers of two. P. Wu and Q. Peng announced the same statement on 12 December 2026
  (doi:10.5281/zenodo.25114467) with a different proof; the introduction of the paper states the comparison.
* **Theorems D and A.** Under (F) and (F1′), six powers of two; under (F) and (F′), seven.

The models (F), (F′) and (F1′) are assumptions on the arithmetic in which the constants were computed (IEEE
binary64 with correctly rounded operations, and stated accuracies for the library functions that occur); Section
10.2 states them. Section 1.6 of the paper says which steps are proved there and which are cited.

`history/2026-11-15/` holds the LaTeX source and the PDF of this paper as they stood on 15 November 2026,
unchanged (their SHA-256 values are in `PACKET.json` and in `NOTICE-2026-12-25.md` at the root of the repository);
the current text differs from them in its account of the literature (abstract, introduction, one paragraph each in
Sections 11 and 17, one locator in Section 9, bibliography) and in the order of three subsections of the
introduction, and in no statement, proof or constant.

**What the code verifies.** Every computed number that a proof of the paper uses is produced by one of six
programs in `code/`, which write to `results/`. `results/profile_parameters.json` (the parameter sets of Table 2 as
exact doubles) is the only input file.

| script | paper | what it computes and checks |
|---|---|---|
| `code/profile_certificate.py` | Section 10: Proposition 10.2, Tables 1 and 2; the mean constant of Section 16.1 | the 21 enclosures of `C₁(α; P)` at the parameter doubles; admissibility; `C̄₁ ≤ 6.6450214`, `C̄₁⁽²⁾ ≤ 6.749476`, `C̄₁⁽ϖ⁾ ≤ 6.644881340`, `β̄ ≤ 3.322740670`, exactly from the stored upper ends; Table 1 as printed and Table 2 as the six-decimal rounding of the parameter file; controls against quadrature and against Lichtman's printed tables |
| `code/profile_certificate.py --compare` | Section 10.3, the comparison with Lichtman's level functions | the same 21 points with Lichtman's three-variable level |
| `code/constants_certificate.py` | Section 11: Lemma 11.3, Proposition 11.4, Theorem 11.5 | `c₁ ≤ 0.789439`, `R₀ ∈ [1.936664, 1.937329]`, `C₀ ∈ [0.660161796690, 0.660161816366]`, `A(3) ≤ 0.013501`, `A(4) ≤ 0.003895`, the direct partial sums and the controls of Section 11 |
| `code/lucas_certificate.py` | Section 16: Lemma 16.6 and the proof of Theorem B | `A_LB ≤ 2.258826579`, `M_L(2,4) ≥ 1.993509772739`, `M_L(1,5) ≥ 1.993495331045`; the margins `m_e`, `m_o` and the break-even value `6.653583` in exact rationals; controls against the printed values of Sun and of Shen and Xu |
| `code/estep_certificate.py` | Section 13: Lemma 13.6 | the rates of the transfer operator at 176 tilts, the constants `A`, `γ`, and the cell checks (R1), (R2) |
| `code/k5_certificate.py` | Section 15: Lemmas 15.7 and 15.10, the proof of Theorem E | the rates in 33 directions at 96 tilts, the window constants `M_k`, the thresholds `c_k` of Table 3, the cell checks, the certificate on the polygon, and `V̂ ≤ 0.947458557` |
| `code/romanov_certificate.py` | Section 17: Theorem 17.8 | the three lower bounds in exact integer and rational arithmetic, and the control against Elsholtz and Schlage-Puchta (`0.107888503` against their `0.10788`) |

The value that `k5_certificate.py` prints as `V(C1 = 6.749476)` is the rounded-root envelope `V̂` of the proof of
Theorem E, an upper bound for `V`; the same holds for its other `V` lines and for the root `7.070305537`.
`estep_certificate.py` and `k5_certificate.py` use only `+ − × /`, comparisons and `nextafter` in binary64, exact
rationals for `π` and `log 2`, and interval arithmetic (60 digits) for `−log₂ r`; the transcendental functions of
`numpy` and `math` raise an error while the bounds are computed. `romanov_certificate.py` uses no floating-point
number in a bound.

Not computed here: the numbers of Remark 14.2 (the paper states that no theorem depends on that remark); the
values `+1.2·10⁻⁴` and `−1.7·10⁻⁴` at the end of Section 7.3, for which `profile_certificate.py` prints the
enclosures `[-2.576e-03, +3.044e-03]` and `[-1.272e-03, +9.286e-04]`; and the comparison, after Lemma 13.6, with a
computation that used the library functions.

**Running it.** From this directory (each script locates `results/` relative to itself):

```text
python -m pip install numpy numba mpmath
python -X utf8 code/profile_certificate.py
python -X utf8 code/profile_certificate.py --compare
python -X utf8 code/constants_certificate.py
python -X utf8 code/lucas_certificate.py
python -X utf8 code/estep_certificate.py
python -X utf8 code/estep_certificate.py --verify
python -X utf8 code/k5_certificate.py
python -X utf8 code/k5_certificate.py --verify
python -X utf8 code/romanov_certificate.py
```

Tested with CPython 3.12.10 on Windows 10 (x86-64), numpy 2.5.3, numba 0.67.0, mpmath 1.3.0; no network access
is needed. `estep_certificate.py` needs numpy and mpmath only. The numba programs use 4 threads unless
`NUMBA_NUM_THREADS` is set, and numba writes its compilation cache beside the scripts unless `NUMBA_CACHE_DIR` is
set. Measured peak memory: `romanov_certificate.py` 4.2 GiB (4.5 GB), `lucas_certificate.py` 1.1 GiB,
`constants_certificate.py` 1.0 GiB, the others below 0.4 GiB. `constants_certificate.py` prints one numpy
`RuntimeWarning: overflow encountered in expm1`: one of two upper bounds is infinite for large arguments, and the
smaller of the two is used.

Order matters in three places: `--compare` reads `results/profile_certificate.json`, and the two `--verify` runs
read `results/estep_certificate.json` and `results/k5_certificate.json`; `k5_certificate.py` imports
`code/estep_certificate.py`. The two `--verify` runs only read. **Every other run overwrites its own files in
`results/`.**

| command | runtime, 4 threads | runtime, 2 threads | writes | verdict |
|---|---|---|---|---|
| `profile_certificate.py` | 498 s | 472 s and 720 s | `results/profile_certificate.{json,txt}` | last line `certificate VALID`; before it `Cbar = … <= 6.6450214: True; <= 6.645022: True`, `Cbar^(2) = …, <= 6.749476: True`, `Cbar^(w) = …, <= 6.644881340: True; …`, `Table 1 … equals the printed table: True` |
| `profile_certificate.py --compare` | 230 s | 377 s | `results/profile_compare.{json,txt}` | no verdict line; `largest increase of the upper end over the profile: 1.823e-04 at alpha = 1/20; largest for alpha >= 0.7: 1.534e-11` and `points where both ends are identical: ['17/20', '18/20', '19/20', '20/20', '183/200']` |
| `constants_certificate.py` | 93 s | 128 s | `results/constants_certificate.{json,txt}` | last line `certificate VALID`; `caps used by the paper: c1 <= 0.789439, R0 <= 1.937329, C0 <= 0.6601618164, A(3) <= 0.013501, A(4) <= 0.003895` |
| `lucas_certificate.py` | 623 s | 874 s | `results/lucas_certificate.{json,txt}` | last line `certificate VALID`; `printed: A_LB <= 2.258826579, M_L(2,4) >= 1.993509772739, M_L(1,5) >= 1.993495331045, 158063 moduli: True`; `Theorem B: … m_e = 0.0034385747 > 0.0034385, m_o = 0.0083849901 > 0.0083849; …: True`; seven lines `control …: PASS` |
| `estep_certificate.py` | 202 s (one thread) | 254 s (one thread) | `results/estep_certificate.{json,txt}` | last line `certificate VALID`; `Lemma 13.6 numbers: H <= 18.72, gamma >= 0.5356559216, v0' >= 0.3689139794, margins >= 0.048043: True` |
| `estep_certificate.py --verify` | 1 s | 2 s | nothing | last line `certificate VALID` |
| `k5_certificate.py` | 219 s | 404 s | `results/k5_certificate.{json,txt}` | `certificate VALID` (the line before the last); `V(C1 = 6.749476) <= 0.947458557 ; 1 - V >= 0.052541443`; `largest C1 with V < 1: 7.070305537` |
| `k5_certificate.py --verify` | 28 s | 31 s | nothing | last line `verify VALID` |
| `romanov_certificate.py` | 226 s | 255 s | `results/romanov_certificate.{json,txt}` | last line `certificate VALID`; `modulus l0*61, per-class constant 6.749476: d >= 0.127532653`; `modulus l0*151, per-class constant 6.645022: d >= 0.129310788`; `modulus l0*61, per-class constant 8 and budget 6.645022: mu = 1/240 (J = 34): d >= 0.119557984` |

The runtimes include numba's compilation and were measured on a 12-thread machine that other programs were using
at the same time. A valid run exits with status 0. A failed run prints `CHECK FAILED: …`, `certificate NOT VALID`,
`certificate FAILED` or `verify FAILED` and exits with status 1 or 2.

**What a rerun reproduces.** The JSON files of `constants_certificate.py`, `lucas_certificate.py`,
`estep_certificate.py`, `k5_certificate.py` and `romanov_certificate.py` do not depend on the number of threads: a
rerun with 2 threads gave the shipped files byte for byte, and their `.txt` files except for the lines that report
elapsed times and the thread count. `profile_certificate.py` adds the row sums of each box sum in parallel, so the
last bits of its double-precision endpoints depend on the number of numba threads; at a fixed number of threads
two runs gave the same bytes. The shipped `profile_certificate.*` and `profile_compare.*` were produced with 4
threads, the default. With 2 threads, 3 of the 42 endpoints differ from the shipped ones, by at most `1.8e-15`;
the endpoints at `α = 183/200` and `α = 1` are the same doubles, the three averages agree to the 16 digits
printed, every line of `profile_certificate.txt` other than timings and the thread count is the same, and every
check passes. In `profile_compare.txt` one printed difference changes (`dn +2.398e-14` becomes `dn +2.309e-14` at
`α = 15/20`); its summary lines are the same. Each run is checked in the same way: every box sum carries the pad
of item (e) of the docstring of `profile_certificate.py`, and the program checks in every kernel call that row
length plus number of rows is below `10⁶`.

**Lean.** `lean/` is a Lean 4 development of exact finite steps of the paper. From that directory, with the
toolchain `lean/lean-toolchain` names:

```text
lake exe cache get
lake env lean ResidueSizeStratification.lean
```

The first command fetches mathlib's prebuilt library; the second elaborates the file and prints the
`#print axioms` block that `lean/axioms.txt` stores. A clean run reports no errors and no warnings, and every
theorem's axiom set is contained in mathlib's standard `[propext, Classical.choice, Quot.sound]`; a `sorryAx`
in any entry would mean that statement is not proved. `lean/README.md` lists exactly which of the paper's
statements are formalized, and which letters of the Lean file correspond to which theorems of the paper.

## Provenance

Artifact-level source paths and SHA-256 digests are in `PACKET.json`.

## Formalization

Status: `library-in-packet`. A standalone Lean 4 / mathlib v4.33.1 project (lean/), one file, formalizing exact finite steps of the paper: the weights of the 2-alpha law and the averages of the certified endpoints (6.645022, 6.749476, 6.644881340); the arithmetic of the criterion of Proposition 11.2 in the proofs of Theorems A and D (0.977589; B_3^2 <= 0.999990694787) with its monotonicity in every constant; the margins of the proof of Theorem B; the shell combination of Theorem 9.5; the certificate |p(u)| <= q|u|^2 of Lemma 15.10 on the 64-sided polygon, proved in full from the thresholds c_k; the exact value of the criterion (V-hat <= 0.947458557, < 1 up to 7.070305) in the proof of Theorem E; the arithmetic of Remark 14.2; and the reductions of Theorems A, B, D, E and 9.5 from their analytic inputs, which are fields of hypothesis structures. No sorry; axioms in lean/axioms.txt (propext, Classical.choice, Quot.sound only). No main theorem and no analytic estimate is formalized, the interval computations are not formalized, and lean/README.md states the boundary statement by statement.

The presence of a Lean directory does not mean that any main theorem of the paper is
machine-checked. The manuscript does not refer to the Lean development; `lean/README.md`
and the file itself state the formalization boundary.

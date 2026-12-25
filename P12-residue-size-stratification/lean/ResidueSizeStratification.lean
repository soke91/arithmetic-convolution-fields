/-
Residue-size stratification of upper-bound sieve constants: the finite steps.

This file checks the exact arithmetic and the logical combination steps behind six results:

* (A) every sufficiently large even integer is a sum of two primes and seven powers of 2,
  without a minor-arc large-value import (Goldbach–Linnik with `K = 7`);
* (B) every sufficiently large integer is a sum of two primes and six Lucas numbers;
* (C) per-class prime-pair caps for Romanov's constant, stratified by residue size;
* (D) every sufficiently large even integer is a sum of two primes and six powers of 2, by a
  weighted criterion with a directional large-deviation polygon (Goldbach–Linnik with `K = 6`);
* (E) every sufficiently large even integer is a sum of two primes and six powers of 2, by the
  Johnston–Trudgian criterion with `i = j = 3`, an exceptional-set estimate for the
  large-deviation constant, and no pointwise bound for the prime sum on the minor arcs;
* (F) every sufficiently large even integer is a sum of two primes and exactly five powers of 2,
  by a hybrid weighted criterion on a large-deviation polygon with 64 directions, an
  exceptional-set estimate for the polygon's complement, and no pointwise bound for the prime
  sum on the minor arcs (Goldbach–Linnik with `K = 5`).

The letters are this file's own. In the paper (`P12-residue-size-stratification.tex`), (A) and (B)
are Theorems A and B, (C) is Theorem 9.5 (the averaged form of Theorem C), (D) is Remark 14.2,
(E) is Theorem D and (F) is Theorem E.

What is proved here:

1. Exact rational arithmetic. The certified upper endpoints of the per-stratum sieve constants
   `C₁(α_i)`, `α_i = i/20`, enter as rational data (`cUp`). From them we prove
   `Σ C₁(α_i)(α_i² − α_{i−1}²) ≤ 6.645022`, the Johnston–Trudgian `K = 7` criterion with
   certified constants (left-hand side `≤ 0.977589 < 1`), the stratified Lucas shift constant
   `β̄ ≤ 3.322741` with the two parity margins, and the stratified per-class cap. For (D), the
   stored singular-series heads, the certificate coefficients and the polygon supports enter as
   rational data, and the criterion values `S₂ ≤ 0.883788`, `S₁ ≤ 0.863214`, `Q₁ ≤ 0.966441`
   are computed exactly from them. For (E): `log 2 ∈ [0.69314718055, 0.69314718056]`, the
   two-point grid average `C̄₁ ≤ 6.749476` from two certified endpoints, and the bracket
   `B₃² ≤ 0.999990694787 < 1` at `c₁ = 0.743399`, `p ≥ 4/9 − 2·10⁻⁹`, monotone in every input.
   For (F): `log 2 ≤ 390207173010335/2⁴⁹`, the major-arc constants `𝒢_ll` from the stored
   singular-series heads, and the exact criterion value `V ≤ 0.947458557 < 1` at
   `C̄₁ = 6.749476`; `V` is increasing in every constant, `< 1` for every `C̄₁ ≤ 7.070305` and
   `> 1` at `7.070306`. The certificate `|P(u)| ≤ q|u|²` on the polygon is proved: rational
   brackets for `cos(π/32)`, `sin(π/32)` from nested square roots, a rational outer polygon,
   Bernstein checks on its 64 edges, and the maximum modulus principle.
2. The logical reduction. Every analytic input is a named hypothesis (a field of a structure):
   the residue-size dependent level of Lichtman's linear sieve, the Pintz–Ruzsa decomposition of
   the minor-arc integral, Johnston–Trudgian's Theorem 2, the imported steps of Sun's
   six-Fibonacci argument and of Tomar's relaxation, and for (D) the singular-series averages,
   the major-arc moments, the minor-arc pricing and the cell-search positivity claim, and for (E)
   the exceptional-set estimate that makes `c₁` admissible and the major arcs at the selected
   `P`, and for (F) the major-arc mean squares, the exceptional-set estimate for the polygon's
   complement and the criterion with its sign pattern. The combination step and every
   inequality chain are proved; the conclusion is an abstract `Prop` field.
3. Elementary lemmas: the weights of the `2α` law, the residue size of `2^μ − 2^ν`, the parity
   of Lucas numbers, the residue size of `L_r − L_s`, and for (D) the geometry of the polygon
   (`|u| ≤ 0.790323` on it, and its symmetry under conjugation).
4. Each hypothesis structure has a member, so no reduction holds vacuously. For (D) the member
   is built from the cell-search claims; for (F) the certificate is a theorem, not a field.

What is not proved here: every analytic statement (the sieve bounds, the circle-method
estimates, the asymptotic `2α` law, the large-value estimates), the interval computation that
produces the certified endpoints `cUp`, the bound on `A_LB` and the local constants `M_L`,
Tomar's linear-programming relaxation for the density, and for (D) the support certificates
that define the polygon, the evaluation of the singular-series heads and the cell search that
shows the certificate polynomials dominate `|W|²` and `|u|⁶` on the polygon, and for (E) the
interval computation of the two grid endpoints and the exceptional-set estimate, and for (F) the
support certificates `h_k` of the polygon, the exact counts behind the singular-series heads and
the exceptional-set estimate. They enter as hypotheses or as data. No `axiom` is declared and no
`sorry` is used.
-/
import Mathlib

namespace ResidueSizeStratification

open Finset

/-! ## 1. The certified profile and the `2α` weights -/

/-- Numerators over `10¹²` of the certified upper endpoints of the per-stratum sieve constant:
entry `i` bounds `C₁(α)` at `α = (i+1)/20`. Each is the stored upper endpoint of the interval
enclosure, rounded up at the twelfth decimal. -/
def cUpNum : Fin 20 → ℕ :=
  ![6466518486341, 6466494382010, 6467270455302, 6469869620337, 6475672540547,
    6487627045076, 6503790899103, 6520491018638, 6538353802534, 6556767359067,
    6576011674790, 6596143559373, 6617121436399, 6639075521893, 6661545468592,
    6685252647566, 6709834141663, 6734711742489, 6759818647441, 6784972436586]

/-- The certified upper endpoint of `C₁((i+1)/20)`. -/
def cUp (i : Fin 20) : ℚ := (cUpNum i : ℚ) / 10 ^ 12

/-- Weight of stratum `i` under the `2α` law: `α_{i+1}² − α_i²` with `α_i = i/20`. -/
def wA (i : Fin 20) : ℚ := (2 * ((i : ℕ) : ℚ) + 1) / 400

theorem wA_eq (i : Fin 20) :
    wA i = ((((i : ℕ) : ℚ) + 1) / 20) ^ 2 - (((i : ℕ) : ℚ) / 20) ^ 2 := by
  unfold wA; ring

theorem wA_nonneg (i : Fin 20) : 0 ≤ wA i := by
  unfold wA; positivity

theorem sum_wA : ∑ i, wA i = 1 := by
  simp [Fin.sum_univ_succ, wA]
  norm_num

/-- The stratified average of the certified endpoints. -/
def cbarUp : ℚ := ∑ i, cUp i * wA i

theorem cbarUp_le : cbarUp ≤ 6645022 / 10 ^ 6 := by
  simp [cbarUp, cUp, wA, cUpNum, Fin.sum_univ_succ]
  norm_num

/-- The average exceeds `6.645021`, so `6.645022` is it rounded up at the sixth decimal. -/
theorem cbarUp_gt : 6645021 / 10 ^ 6 < cbarUp := by
  simp [cbarUp, cUp, wA, cUpNum, Fin.sum_univ_succ]
  norm_num

/-- The endpoint at `α = 1`. -/
theorem cUp_one_le : cUp 19 ≤ 6784973 / 10 ^ 6 := by
  simp [cUp, cUpNum]
  norm_num

/-- A weighted sum of reals is bounded by the same weighted sum of rational upper bounds. -/
theorem weighted_le {C : Fin 20 → ℝ} {u w : Fin 20 → ℚ} (hw : ∀ i, 0 ≤ w i)
    (hC : ∀ i, C i ≤ u i) : ∑ i, C i * (w i : ℝ) ≤ ((∑ i, u i * w i : ℚ) : ℝ) := by
  push_cast
  apply Finset.sum_le_sum
  intro i _
  exact mul_le_mul_of_nonneg_right (hC i) (by exact_mod_cast hw i)

/-- Any constants below the certified endpoints have `2α`-average at most `6.645022`. -/
theorem stratified_average_le {C : Fin 20 → ℝ} (hC : ∀ i, C i ≤ cUp i) :
    ∑ i, C i * (wA i : ℝ) ≤ 6645022 / 10 ^ 6 := by
  have h1 := weighted_le wA_nonneg hC
  have h2 : ((cbarUp : ℚ) : ℝ) ≤ ((6645022 / 10 ^ 6 : ℚ) : ℝ) := by exact_mod_cast cbarUp_le
  have h3 : ((∑ i, cUp i * wA i : ℚ) : ℝ) = (cbarUp : ℝ) := rfl
  push_cast at h2
  linarith

/-! ## 2. A monotonicity lemma -/

/-- `a c ≤ b d` from `a ≤ b`, `0 ≤ c ≤ d` and `0 ≤ b`, without a sign condition on `a`. -/
theorem mul_le_mul_of_le_of_le' {a b c d : ℝ} (hab : a ≤ b) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hcd : c ≤ d) : a * c ≤ b * d := by
  rcases le_total a 0 with ha | ha
  · nlinarith [mul_nonneg hb (hc.trans hcd)]
  · exact mul_le_mul hab hcd hc hb

/-! ## 3. The Johnston–Trudgian criterion at `K = 7` -/

/-- Upper value used for `log 2`. -/
def log2Up : ℚ := 6931471806 / 10 ^ 10

/-- `log 2 ≤ 0.6931471806`, from forty terms of the series `−log(1 − x) = Σ xⁿ/n` at `x = 1/2`
(remainder at most `2⁻⁴⁰`). -/
theorem log_two_le : Real.log 2 ≤ (log2Up : ℝ) := by
  have t : |(2⁻¹ : ℝ)| = 2⁻¹ := by rw [abs_of_pos]; norm_num
  have z := Real.abs_log_sub_add_sum_range_le (show |(2⁻¹ : ℝ)| < 1 by rw [t]; norm_num) 40
  rw [t] at z
  rw [show (1 : ℝ) - 2⁻¹ = 2⁻¹ by norm_num, Real.log_inv] at z
  have h := (abs_le.1 z).1
  simp only [sum_range_succ, sum_range_zero] at h
  norm_num at h
  unfold log2Up
  push_cast
  linarith

/-- Upper values of the constants of the criterion, each from a certified computation: the
large-deviation constant `c₁` of `G(α) = Σ_{ν ≤ L} e(2^ν α)` at rate `3/5`, the constants
`A(3)`, `A(4)` of the moments `Σ r_k(n)²`, the singular-series constant
`R₀ = Σ_m f(m)/ord_m(2) ∈ [1.936664, 1.937329]` and the twin-prime constant `C₀`. -/
def c1Up : ℚ := 789439 / 10 ^ 6
def A3Up : ℚ := 13501 / 10 ^ 6
def A4Up : ℚ := 3895 / 10 ^ 6
def R0Lo : ℚ := 1936664 / 10 ^ 6
def R0Up : ℚ := 1937329 / 10 ^ 6
def C0Up : ℚ := 6601618164 / 10 ^ 10
/-- Upper value of `1 − log P / log N` for `P = N^{4/9 − ε₀}`, `ε₀ ≤ 10⁻⁶`. -/
def nuUp : ℚ := 5 / 9 + 1 / 10 ^ 6

/-- The averaged constant `C̄₂′ = ½(C̄₁ − 2)R₀C₀ + (1 − log P/log N)(log 2)/2`. -/
noncomputable def c2bar (Cbar R0 C0 nu : ℝ) : ℝ :=
  (Cbar - 2) / 2 * R0 * C0 + nu * Real.log 2 / 2

/-- The left-hand side of the criterion at `K = 7`:
`√(A(4) + C̄₂′c₁⁶) · √(A(3) + C̄₂′c₁⁴)`. -/
noncomputable def jtLHS (A3 A4 c1 c2 : ℝ) : ℝ :=
  Real.sqrt (A4 + c2 * c1 ^ 6) * Real.sqrt (A3 + c2 * c1 ^ 4)

/-- Rational upper values of `C̄₂′`, of the two brackets and of their product at `C̄₁ = B`. -/
def c2Up (B : ℚ) : ℚ := (B - 2) / 2 * R0Up * C0Up + nuUp * log2Up / 2
def bracket4Up (B : ℚ) : ℚ := A4Up + c2Up B * c1Up ^ 6
def bracket3Up (B : ℚ) : ℚ := A3Up + c2Up B * c1Up ^ 4
def jtProductUp (B : ℚ) : ℚ := bracket4Up B * bracket3Up B

/-- The constants of the criterion, with their certified bounds. -/
structure JTConstants where
  c1 : ℝ
  A3 : ℝ
  A4 : ℝ
  R0 : ℝ
  C0 : ℝ
  /-- `1 − log P / log N`. -/
  nu : ℝ
  c1_nonneg : 0 ≤ c1
  c1_le : c1 ≤ (c1Up : ℝ)
  A3_le : A3 ≤ (A3Up : ℝ)
  A4_le : A4 ≤ (A4Up : ℝ)
  R0_ge : (R0Lo : ℝ) ≤ R0
  R0_le : R0 ≤ (R0Up : ℝ)
  C0_nonneg : 0 ≤ C0
  C0_le : C0 ≤ (C0Up : ℝ)
  nu_nonneg : 0 ≤ nu
  nu_le : nu ≤ (nuUp : ℝ)

namespace JTConstants

variable (K : JTConstants)

theorem R0_nonneg : 0 ≤ K.R0 :=
  le_trans (by unfold R0Lo; positivity) K.R0_ge

theorem c2bar_le {Cbar : ℝ} {B : ℚ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ)) :
    c2bar Cbar K.R0 K.C0 K.nu ≤ (c2Up B : ℝ) := by
  have hB' : (2 : ℝ) ≤ (B : ℝ) := by exact_mod_cast hB
  have hRC : K.R0 * K.C0 ≤ (R0Up : ℝ) * (C0Up : ℝ) :=
    mul_le_mul K.R0_le K.C0_le K.C0_nonneg (by unfold R0Up; positivity)
  have h1 : (Cbar - 2) * (K.R0 * K.C0) ≤ ((B : ℝ) - 2) * ((R0Up : ℝ) * (C0Up : ℝ)) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (mul_nonneg K.R0_nonneg K.C0_nonneg) hRC
  have h2 : K.nu * Real.log 2 ≤ (nuUp : ℝ) * (log2Up : ℝ) :=
    mul_le_mul K.nu_le log_two_le (Real.log_nonneg (by norm_num)) (by unfold nuUp; positivity)
  unfold c2bar c2Up
  push_cast
  nlinarith [h1, h2]

theorem bracket_le {c2 : ℝ} {B : ℚ} (hB : 2 ≤ B) (hc2 : c2 ≤ (c2Up B : ℝ)) (n : ℕ) :
    c2 * K.c1 ^ n ≤ (c2Up B : ℝ) * (c1Up : ℝ) ^ n := by
  have h0 : (0 : ℚ) ≤ c2Up B := by
    unfold c2Up R0Up C0Up nuUp log2Up
    have : (0 : ℚ) ≤ B - 2 := by linarith
    positivity
  have hpow : K.c1 ^ n ≤ (c1Up : ℝ) ^ n := pow_le_pow_left₀ K.c1_nonneg K.c1_le n
  exact mul_le_mul_of_le_of_le' hc2 (by exact_mod_cast h0) (pow_nonneg K.c1_nonneg n) hpow

/-- The criterion's left-hand side is bounded by the square root of the rational bracket
product, whenever `C̄₁ ≤ B`. -/
theorem jtLHS_le {Cbar : ℝ} {B : ℚ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ)) :
    jtLHS K.A3 K.A4 K.c1 (c2bar Cbar K.R0 K.C0 K.nu) ≤
      Real.sqrt ((jtProductUp B : ℚ) : ℝ) := by
  have hc2 := K.c2bar_le hB hC
  have h4 : K.A4 + c2bar Cbar K.R0 K.C0 K.nu * K.c1 ^ 6 ≤ ((bracket4Up B : ℚ) : ℝ) := by
    unfold bracket4Up; push_cast; linarith [K.bracket_le hB hc2 6, K.A4_le]
  have h3 : K.A3 + c2bar Cbar K.R0 K.C0 K.nu * K.c1 ^ 4 ≤ ((bracket3Up B : ℚ) : ℝ) := by
    unfold bracket3Up; push_cast; linarith [K.bracket_le hB hc2 4, K.A3_le]
  have h4n : (0 : ℝ) ≤ ((bracket4Up B : ℚ) : ℝ) := by
    have : (0 : ℚ) ≤ bracket4Up B := by
      unfold bracket4Up c2Up A4Up R0Up C0Up nuUp log2Up c1Up
      have : (0 : ℚ) ≤ B - 2 := by linarith
      positivity
    exact_mod_cast this
  unfold jtLHS jtProductUp
  push_cast
  rw [Real.sqrt_mul h4n]
  exact mul_le_mul (Real.sqrt_le_sqrt h4) (Real.sqrt_le_sqrt h3) (Real.sqrt_nonneg _)
    (Real.sqrt_nonneg _)

end JTConstants

/-- The bracket product at the certified average (with a pad of `10⁻⁶` on `C̄₁`). -/
theorem jtProduct_at_certified : jtProductUp (cbarUp + 1 / 10 ^ 6) ≤ 9556802 / 10 ^ 7 := by
  simp [jtProductUp, bracket4Up, bracket3Up, c2Up, cbarUp, cUp, wA, cUpNum, Fin.sum_univ_succ,
    A3Up, A4Up, R0Up, C0Up, nuUp, log2Up, c1Up]
  norm_num

/-- The bracket product at `C̄₁ = 6.645022` is below `0.977589²`. -/
theorem jtProduct_at_bound : jtProductUp (6645022 / 10 ^ 6) ≤ (977589 / 10 ^ 6) ^ 2 := by
  simp [jtProductUp, bracket4Up, bracket3Up, c2Up, A3Up, A4Up, R0Up, C0Up, nuUp, log2Up, c1Up]
  norm_num

/-- The criterion holds for every `C̄₁ ≤ 6.759321`. -/
theorem jtProduct_at_threshold : jtProductUp (6759321 / 10 ^ 6) < 1 := by
  simp [jtProductUp, bracket4Up, bracket3Up, c2Up, A3Up, A4Up, R0Up, C0Up, nuUp, log2Up, c1Up]
  norm_num

/-- With the same upper constants the bracket product exceeds `1` at `C̄₁ = 6.759322`, so the
threshold `6.759321` cannot be raised in the sixth decimal with these constants. -/
theorem jtProduct_above_threshold : 1 < jtProductUp (6759322 / 10 ^ 6) := by
  simp [jtProductUp, bracket4Up, bracket3Up, c2Up, A3Up, A4Up, R0Up, C0Up, nuUp, log2Up, c1Up]
  norm_num

namespace JTConstants

variable (K : JTConstants)

/-- At any `C̄₁ ≤ 6.645022` the left-hand side of the criterion is at most `0.977589`. -/
theorem jtLHS_certified {Cbar : ℝ} (hC : Cbar ≤ 6645022 / 10 ^ 6) :
    jtLHS K.A3 K.A4 K.c1 (c2bar Cbar K.R0 K.C0 K.nu) ≤ 977589 / 10 ^ 6 := by
  have h := K.jtLHS_le (Cbar := Cbar) (B := 6645022 / 10 ^ 6) (by norm_num) (by push_cast; linarith)
  have hq : ((jtProductUp (6645022 / 10 ^ 6) : ℚ) : ℝ) ≤ ((977589 / 10 ^ 6 : ℝ)) ^ 2 := by
    have := jtProduct_at_bound
    have : ((jtProductUp (6645022 / 10 ^ 6) : ℚ) : ℝ) ≤ (((977589 / 10 ^ 6) ^ 2 : ℚ) : ℝ) := by
      exact_mod_cast this
    push_cast at this
    exact this
  calc jtLHS K.A3 K.A4 K.c1 (c2bar Cbar K.R0 K.C0 K.nu)
      ≤ Real.sqrt ((jtProductUp (6645022 / 10 ^ 6) : ℚ) : ℝ) := h
    _ ≤ Real.sqrt (((977589 / 10 ^ 6 : ℝ)) ^ 2) := Real.sqrt_le_sqrt hq
    _ = 977589 / 10 ^ 6 := Real.sqrt_sq (by norm_num)

/-- The criterion `LHS < 1` at `K = 7` for every `C̄₁ ≤ 6.759321`. -/
theorem jtLHS_lt_one {Cbar : ℝ} (hC : Cbar ≤ 6759321 / 10 ^ 6) :
    jtLHS K.A3 K.A4 K.c1 (c2bar Cbar K.R0 K.C0 K.nu) < 1 := by
  have h := K.jtLHS_le (Cbar := Cbar) (B := 6759321 / 10 ^ 6) (by norm_num) (by push_cast; linarith)
  have hq : ((jtProductUp (6759321 / 10 ^ 6) : ℚ) : ℝ) < 1 := by
    exact_mod_cast jtProduct_at_threshold
  calc jtLHS K.A3 K.A4 K.c1 (c2bar Cbar K.R0 K.C0 K.nu)
      ≤ Real.sqrt ((jtProductUp (6759321 / 10 ^ 6) : ℚ) : ℝ) := h
    _ < 1 := (Real.sqrt_lt' one_pos).2 (by rw [one_pow]; exact hq)

end JTConstants

/-! ## 4. Result A: the logical reduction for `K = 7`

The minor-arc integral `∫_𝔪 |SG|²` is split (Parseval) into a diagonal part, the off-diagonal
sieve part `Σ_{μ≠ν} R(2^μ − 2^ν)` and the off-diagonal major-arc part
`Σ_{μ≠ν} R₁(2^μ − 2^ν)`. All quantities below are asymptotic sizes normalised by `2NL²`. The
off-diagonal sieve part is cut into twenty shells by `max(μ, ν)`; on shell `j` every shift
satisfies `0 < |h| < N^{(j+1)/20}`. -/

/-- The analytic inputs of the `K = 7` argument, as hypotheses. -/
structure GoldbachLinnikK7 extends JTConstants where
  /-- The conclusion: every sufficiently large even integer is a sum of two primes and seven
  powers of `2`. -/
  Rep : Prop
  /-- `PairBound j c`: for every `ε' > 0` and all large `N`,
  `#{p ≤ N : p + h prime} ≤ (c + ε') C₀ N (log N)⁻² 𝔓(h)` for all `0 < h < N^{(j+1)/20}`. -/
  PairBound : Fin 20 → ℝ → Prop
  /-- `MeanSquare c`: for `k = 3, 4`, every `ε > 0` and all large `N`,
  `Σ_{n ≤ N} r'_k(n)² ≤ 2NL^{2k}(1 + A(k) + c c₁^{2k−2} + ε)`. -/
  MeanSquare : ℝ → Prop
  /-- The sieve constant of stratum `j`, i.e. at residue size `α = (j+1)/20`. -/
  C : Fin 20 → ℝ
  /-- Normalised sizes: minor-arc integral, diagonal, off-diagonal major arcs, shells. -/
  minor : ℝ
  diag : ℝ
  major : ℝ
  shell : Fin 20 → ℝ
  /-- (L) Lichtman's linear-sieve level, uniform in residues of size `x^α`, gives the
  prime-pair bound on stratum `j` with the constant `C j`. -/
  level : ∀ j, PairBound j (C j)
  /-- The certified enclosure of the sieve constant. -/
  certified : ∀ j, C j ≤ (cUp j : ℝ)
  /-- (PR) The Parseval decomposition of the minor-arc integral. -/
  decomp : minor ≤ diag + ∑ j, shell j - major
  /-- (PR) The diagonal, from the prime number theorem and the lower bound
  `R₁(0) ≥ (1 − o(1)) N log P`. -/
  diagonal : diag ≤ nu * Real.log 2 / 2
  /-- (PR) The shell bound: the prime-pair bound with constant `c` on stratum `j`, summed with
  the `2α` law (shell `j` carries the share `wA j` of `Σ 𝔓(h) ∼ R₀L²`). -/
  shell_le : ∀ j c, PairBound j c → shell j ≤ c * (wA j : ℝ) * C0 * R0 / 2
  /-- (PR) The averaged major-arc subtraction: `Σ_{μ≠ν} R₁(2^μ − 2^ν) ∼ 2C₀R₀NL²`. -/
  major_ge : C0 * R0 ≤ major
  /-- (PR) The mean-square lemma: the minor-arc bound gives the mean-square bound. -/
  meanSquare : ∀ c, minor ≤ c → MeanSquare c
  /-- (JT) Theorem 2 at `K = 7`. -/
  jt : ∀ c, MeanSquare c → jtLHS A3 A4 c1 c < 1 → Rep

namespace GoldbachLinnikK7

variable (I : GoldbachLinnikK7)

/-- The averaged sieve constant `C̄₁ = Σ_j C_j (α_{j+1}² − α_j²)`. -/
noncomputable def Cbar : ℝ := ∑ j, I.C j * (wA j : ℝ)

theorem Cbar_le : I.Cbar ≤ 6645022 / 10 ^ 6 := stratified_average_le I.certified

/-- The averaged mean-square lemma: the minor-arc integral is at most `C̄₂′`. -/
theorem minor_le : I.minor ≤ c2bar I.Cbar I.R0 I.C0 I.nu := by
  have hs : ∑ j, I.shell j ≤ ∑ j, I.C j * (wA j : ℝ) * I.C0 * I.R0 / 2 :=
    Finset.sum_le_sum fun j _ => I.shell_le j (I.C j) (I.level j)
  have he : ∑ j, I.C j * (wA j : ℝ) * I.C0 * I.R0 / 2 = I.Cbar * I.C0 * I.R0 / 2 := by
    unfold Cbar
    rw [Finset.sum_mul, Finset.sum_mul, Finset.sum_div]
  have := I.decomp
  have := I.diagonal
  have := I.major_ge
  unfold c2bar
  nlinarith

/-- **Result A.** The hypotheses give the conclusion. -/
theorem rep : I.Rep := by
  have hms := I.meanSquare _ I.minor_le
  refine I.jt _ hms ?_
  exact I.toJTConstants.jtLHS_lt_one (by linarith [I.Cbar_le])

/-- With the same hypotheses, the left-hand side is at most `0.977589`. -/
theorem lhs_le : jtLHS I.A3 I.A4 I.c1 (c2bar I.Cbar I.R0 I.C0 I.nu) ≤ 977589 / 10 ^ 6 :=
  I.toJTConstants.jtLHS_certified I.Cbar_le

end GoldbachLinnikK7

/-! ## 5. Result B: two primes and six Lucas numbers -/

/-- Compressed bin edges `x_i = min(1, α_i/ϑ) = min(1, 100 i/1999)`, `ϑ = 1999/2000`. -/
def xL (i : ℕ) : ℚ := if i ≤ 19 then 100 * (i : ℚ) / 1999 else 1

theorem xL_eq_min (i : ℕ) (hi : i ≤ 20) : xL i = min 1 (100 * (i : ℚ) / 1999) := by
  unfold xL
  split_ifs with h
  · have : (i : ℚ) ≤ 19 := by exact_mod_cast h
    rw [min_eq_right (by linarith)]
  · have : i = 20 := by omega
    subst this
    norm_num

/-- Weight of bin `i`: `x_{i+1}² − x_i²`. -/
def wL (i : Fin 20) : ℚ := xL ((i : ℕ) + 1) ^ 2 - xL (i : ℕ) ^ 2

theorem wL_nonneg (i : Fin 20) : 0 ≤ wL i := by
  fin_cases i <;> simp [wL, xL] <;> norm_num

theorem sum_wL : ∑ i, wL i = 1 := by
  norm_num [Fin.sum_univ_succ, wL, xL]

/-- The compressed average of the certified endpoints. -/
def cthUp : ℚ := ∑ i, cUp i * wL i

/-- The exact value of the compressed average. -/
theorem cthUp_eq : cthUp = 13276476239565011293 / 1998000500000000000 := by
  simp [cthUp, cUp, wL, xL, cUpNum, Fin.sum_univ_succ]
  norm_num

theorem cthUp_le : cthUp ≤ 6644881340 / 10 ^ 9 := by
  rw [cthUp_eq]; norm_num

/-- `C̄₁^{(ϑ)} ≤ 6.644882`, and `6.644882` is the average rounded up at the sixth decimal. -/
theorem cthUp_le6 : cthUp ≤ 6644882 / 10 ^ 6 := by
  rw [cthUp_eq]; norm_num

theorem cthUp_gt6 : 6644881 / 10 ^ 6 < cthUp := by
  rw [cthUp_eq]; norm_num

/-- Sun's reserve `0.0003` on the shift constant. -/
def reserve : ℚ := 3 / 10 ^ 4

/-- The stratified shift constant `β̄ = C̄₁^{(ϑ)}/2 + 0.0003` at the certified endpoints. -/
def betaUp : ℚ := cthUp / 2 + reserve

theorem betaBar_le : betaUp ≤ 3322741 / 10 ^ 6 := by
  unfold betaUp reserve
  linarith [cthUp_le]

theorem betaBar_gt : 3322740 / 10 ^ 6 < betaUp := by
  unfold betaUp reserve
  linarith [cthUp_gt6]

/-- Fixed constants of the six-term criterion. -/
def omega : ℚ := 1 / 10 ^ 4
def lamE : ℚ := 1183 / 2000
def lamO : ℚ := 349 / 1000
def dB : ℚ := 72218 / 10 ^ 5
def ML24Low : ℚ := 1993509772739 / 10 ^ 12
def ML15Low : ℚ := 1993495331045 / 10 ^ 12

/-- The upper bound for the minor-arc energy, `E = (β − (1 − ω))A + 0.61 d_B`. -/
def energyUp (beta A : ℚ) : ℚ := (beta - (1 - omega)) * A + 61 / 100 * dB

/-- Even margin `(1 − ω) M_L(2,4) − λ_e² E`. -/
def marginE (beta A : ℚ) : ℚ := (1 - omega) * ML24Low - lamE ^ 2 * energyUp beta A
/-- Odd margin `(1 − ω) M_L(1,5) − λ_o E`. -/
def marginO (beta A : ℚ) : ℚ := (1 - omega) * ML15Low - lamO * energyUp beta A

/-- The margins at the exact `β̄` of the certified endpoints. -/
theorem marginE_pos : 34385 / 10 ^ 7 < marginE betaUp (2258826579 / 10 ^ 9) := by
  simp [marginE, energyUp, betaUp, cthUp_eq, reserve, omega, lamE, dB, ML24Low]; norm_num

theorem marginO_pos : 83849 / 10 ^ 7 < marginO betaUp (2258826579 / 10 ^ 9) := by
  simp [marginO, energyUp, betaUp, cthUp_eq, reserve, omega, lamO, dB, ML15Low]; norm_num

/-- The same margins with the alternative bound `A_LB < 2.255`. -/
theorem marginE_pos' : 65484 / 10 ^ 7 < marginE betaUp (2255 / 10 ^ 3) := by
  simp [marginE, energyUp, betaUp, cthUp_eq, reserve, omega, lamE, dB, ML24Low]; norm_num

theorem marginO_pos' : 114870 / 10 ^ 7 < marginO betaUp (2255 / 10 ^ 3) := by
  simp [marginO, energyUp, betaUp, cthUp_eq, reserve, omega, lamO, dB, ML15Low]; norm_num

/-- With `β̄` replaced by its rounded value `3.322741` the margins are still above `0.0034383`
and `0.0083847`. -/
theorem margins_pos_rounded :
    34383 / 10 ^ 7 < marginE (3322741 / 10 ^ 6) (2258826579 / 10 ^ 9) ∧
      83847 / 10 ^ 7 < marginO (3322741 / 10 ^ 6) (2258826579 / 10 ^ 9) := by
  refine ⟨?_, ?_⟩ <;>
    simp [marginE, marginO, energyUp, omega, lamE, lamO, dB, ML24Low, ML15Low] <;> norm_num

/-- With the uniform shift constant `3.391` the even and odd expressions are negative at the
same values of `A_LB` and `M_L`. -/
theorem uniform_margins_neg :
    marginE (3391 / 10 ^ 3) (2258826579 / 10 ^ 9) < 0 ∧
      marginO (3391 / 10 ^ 3) (2258826579 / 10 ^ 9) < 0 ∧
      marginE (3391 / 10 ^ 3) (2255 / 10 ^ 3) < 0 ∧
      marginO (3391 / 10 ^ 3) (2255 / 10 ^ 3) < 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp [marginE, marginO, energyUp, omega, lamE, lamO, dB, ML24Low, ML15Low] <;> norm_num

/-- The analytic inputs of the six-Lucas argument, as hypotheses. All quantities are
asymptotic sizes normalised by `N J_B²`. -/
structure TwoPrimesSixLucas where
  /-- The conclusion: every sufficiently large `N` is `p₁ + p₂ + L_{m₁} + ⋯ + L_{m₆}`, with two
  of the `m_i` divisible by `3` for even `N` and one for odd `N`. -/
  Rep : Prop
  /-- `ShiftBound i b`: `Z_N(h) ≤ (b + o(1)) 𝔖(h) N` for every `h = L_r − L_s`, `r ≠ s` not
  divisible by `3`, with `max(r, s)` in bin `i`, i.e. `x_i J < max(r, s) ≤ x_{i+1} J`. -/
  ShiftBound : Fin 20 → ℝ → Prop
  /-- The sieve constant of stratum `i`. -/
  C : Fin 20 → ℝ
  eps : ℝ
  /-- Limit of the singular-series average of the odd Lucas class. -/
  ALB : ℝ
  /-- Local constants of the major arcs. -/
  ML24 : ℝ
  ML15 : ℝ
  /-- Normalised minor-arc energy `∫_𝔪 |S|²|B|²` of the odd class. -/
  energy : ℝ
  certified : ∀ i, C i ≤ (cUp i : ℝ)
  eps_nonneg : 0 ≤ eps
  eps_le : eps ≤ (reserve : ℝ)
  ALB_nonneg : 0 ≤ ALB
  ALB_le : ALB ≤ ((2258826579 / 10 ^ 9 : ℚ) : ℝ)
  ML24_ge : (ML24Low : ℝ) ≤ ML24
  ML15_ge : (ML15Low : ℝ) ≤ ML15
  /-- (L) The residue-size dependent level: on bin `i` the shifts satisfy `|h| < N^{α_{i+1}}`,
  so the prime-pair bound holds with `C i / 2 + ε`. -/
  level : ∀ i, ShiftBound i (C i / 2 + eps)
  /-- (S) The minor-arc energy bound with bin-wise shift constants (diagonal `0.61 d_B`; bin `i`
  carries the share `wL i` of the singular-series mass `A_LB`). -/
  energy_le : ∀ b : Fin 20 → ℝ, (∀ i, ShiftBound i (b i)) →
    energy ≤ 61 / 100 * (dB : ℝ) + ∑ i, (b i - (1 - (omega : ℝ))) * (wL i : ℝ) * ALB
  /-- (S) Major arcs, large values and the parity split: positive margins give the
  representations. -/
  assembly : 0 < (1 - (omega : ℝ)) * ML24 - (lamE : ℝ) ^ 2 * energy →
    0 < (1 - (omega : ℝ)) * ML15 - (lamO : ℝ) * energy → Rep

namespace TwoPrimesSixLucas

variable (I : TwoPrimesSixLucas)

/-- The stratified shift constant `β̄_ε = ½ Σ C_i (x_{i+1}² − x_i²) + ε`. -/
noncomputable def betaBar : ℝ := (∑ i, I.C i * (wL i : ℝ)) / 2 + I.eps

theorem betaBar_le_betaUp : I.betaBar ≤ (betaUp : ℝ) := by
  have h1 := weighted_le wL_nonneg I.certified
  have h3 : ((∑ i, cUp i * wL i : ℚ) : ℝ) = (cthUp : ℝ) := rfl
  have := I.eps_le
  unfold betaBar betaUp
  push_cast
  linarith

theorem betaBar_le' : I.betaBar ≤ 3322741 / 10 ^ 6 := by
  have h2 : ((betaUp : ℚ) : ℝ) ≤ ((3322741 / 10 ^ 6 : ℚ) : ℝ) := by
    exact_mod_cast betaBar_le
  push_cast at h2
  linarith [I.betaBar_le_betaUp]

/-- The bins combine into `E ≤ (β̄ − (1 − ω)) A_LB + 0.61 d_B`. -/
theorem energy_le_betaBar :
    I.energy ≤ (I.betaBar - (1 - (omega : ℝ))) * I.ALB + 61 / 100 * (dB : ℝ) := by
  have h := I.energy_le (fun i => I.C i / 2 + I.eps) I.level
  have hsum : ∑ i, (I.C i / 2 + I.eps - (1 - (omega : ℝ))) * (wL i : ℝ) * I.ALB =
      (I.betaBar - (1 - (omega : ℝ))) * I.ALB := by
    have hw : ∑ i, (wL i : ℝ) = 1 := by exact_mod_cast sum_wL
    have hi : ∀ i, (I.C i / 2 + I.eps - (1 - (omega : ℝ))) * (wL i : ℝ) * I.ALB =
        I.C i * (wL i : ℝ) * (I.ALB / 2) + (I.eps - (1 - (omega : ℝ))) * I.ALB * (wL i : ℝ) := by
      intro i; ring
    rw [Finset.sum_congr rfl (fun i _ => hi i), Finset.sum_add_distrib, ← Finset.sum_mul,
      ← Finset.mul_sum, hw]
    unfold betaBar
    ring
  linarith

theorem energy_le_up : I.energy ≤ (energyUp betaUp (2258826579 / 10 ^ 9) : ℝ) := by
  have h := I.energy_le_betaBar
  have hb := I.betaBar_le_betaUp
  have h0 : (0 : ℝ) ≤ (betaUp : ℝ) - (1 - (omega : ℝ)) := by
    have : (0 : ℚ) ≤ betaUp - (1 - omega) := by
      have := betaBar_gt
      unfold omega
      linarith
    exact_mod_cast this
  have hm : (I.betaBar - (1 - (omega : ℝ))) * I.ALB ≤
      ((betaUp : ℝ) - (1 - (omega : ℝ))) * ((2258826579 / 10 ^ 9 : ℚ) : ℝ) :=
    mul_le_mul_of_le_of_le' (by linarith) h0 I.ALB_nonneg I.ALB_le
  unfold energyUp
  push_cast at hm ⊢
  linarith

/-- **Result B.** The hypotheses give the conclusion, with margins above `0.0034385` (even
`N`) and `0.0083849` (odd `N`). -/
theorem rep : I.Rep := by
  have hE := I.energy_le_up
  have he := marginE_pos
  have ho := marginO_pos
  have he' : ((34385 / 10 ^ 7 : ℚ) : ℝ) <
      ((marginE betaUp (2258826579 / 10 ^ 9) : ℚ) : ℝ) := by exact_mod_cast he
  have ho' : ((83849 / 10 ^ 7 : ℚ) : ℝ) <
      ((marginO betaUp (2258826579 / 10 ^ 9) : ℚ) : ℝ) := by exact_mod_cast ho
  unfold marginE at he'
  unfold marginO at ho'
  push_cast at he' ho' hE
  have h24 := I.ML24_ge
  have h15 := I.ML15_ge
  have hω : (0 : ℝ) ≤ 1 - (omega : ℝ) := by unfold omega; norm_num
  apply I.assembly
  · have : (1 - (omega : ℝ)) * (ML24Low : ℝ) ≤ (1 - (omega : ℝ)) * I.ML24 :=
      mul_le_mul_of_nonneg_left h24 hω
    have : (lamE : ℝ) ^ 2 * I.energy ≤ (lamE : ℝ) ^ 2 * _ :=
      mul_le_mul_of_nonneg_left hE (by positivity)
    unfold omega lamE ML24Low at *
    push_cast at *
    linarith
  · have : (1 - (omega : ℝ)) * (ML15Low : ℝ) ≤ (1 - (omega : ℝ)) * I.ML15 :=
      mul_le_mul_of_nonneg_left h15 hω
    have : (lamO : ℝ) * I.energy ≤ (lamO : ℝ) * _ :=
      mul_le_mul_of_nonneg_left hE (by unfold lamO; norm_num)
    unfold omega lamO ML15Low at *
    push_cast at *
    linarith

end TwoPrimesSixLucas

/-! ## 6. Result C: stratified per-class caps -/

/-- The inputs of the stratified per-class cap, as hypotheses. All quantities are asymptotic
sizes in the unit of the per-class count. -/
structure RomanovClassCap where
  /-- `PairBound i c`: the per-class prime-pair bound
  `#{(p₁, p₂) : p₂ ≡ k (ℓ), p₁ − p₂ = h} ≤ (c + ε) C₀ N 𝔓_ℓ(h)/(φ(ℓ) log² N)`
  for all `0 < |h| < N^{(i+1)/20}`. -/
  PairBound : Fin 20 → ℝ → Prop
  /-- The sieve constant of stratum `i`. -/
  C : Fin 20 → ℝ
  eps : ℝ
  /-- The singular-series mass `T(c)` of the residue-pair group. -/
  T : ℝ
  /-- The per-class count `Y_k(G)` and its shell parts. -/
  Y : ℝ
  shell : Fin 20 → ℝ
  certified : ∀ i, C i ≤ (cUp i : ℝ)
  eps_nonneg : 0 ≤ eps
  T_nonneg : 0 ≤ T
  /-- (L) The level for the character-twisted sequence, uniform in residues of size `x^α`. -/
  level : ∀ i, PairBound i (C i)
  /-- The per-group `2α` law: shell `i` carries the share `wA i` of the mass `T`. -/
  shell_le : ∀ i c, PairBound i c → shell i ≤ (c + eps) * (wA i : ℝ) * T
  /-- The shells cover the count. -/
  decomp : Y ≤ ∑ i, shell i

namespace RomanovClassCap

variable (I : RomanovClassCap)

/-- **Result C.** The stratified per-class cap `Y ≤ (C̄₁ + ε) T` with `C̄₁ ≤ 6.645022`. -/
theorem cap : I.Y ≤ (6645022 / 10 ^ 6 + I.eps) * I.T := by
  have hs : ∑ i, I.shell i ≤ ∑ i, (I.C i + I.eps) * (wA i : ℝ) * I.T :=
    Finset.sum_le_sum fun i _ => I.shell_le i (I.C i) (I.level i)
  have hw : ∑ i, (wA i : ℝ) = 1 := by exact_mod_cast sum_wA
  have he : ∑ i, (I.C i + I.eps) * (wA i : ℝ) * I.T =
      (∑ i, I.C i * (wA i : ℝ) + I.eps) * I.T := by
    have hi : ∀ i, (I.C i + I.eps) * (wA i : ℝ) * I.T =
        I.C i * (wA i : ℝ) * I.T + I.eps * I.T * (wA i : ℝ) := by
      intro i; ring
    rw [Finset.sum_congr rfl (fun i _ => hi i), Finset.sum_add_distrib, ← Finset.sum_mul,
      ← Finset.mul_sum, hw]
    ring
  have hC := stratified_average_le I.certified
  have hm : (∑ i, I.C i * (wA i : ℝ) + I.eps) * I.T ≤ (6645022 / 10 ^ 6 + I.eps) * I.T :=
    mul_le_mul_of_nonneg_right (by linarith) I.T_nonneg
  linarith [I.decomp]

end RomanovClassCap

/-- The unstratified per-class cap at `α = 1`: any constant below the certified endpoint is at
most `6.784973`. -/
theorem class_cap_alpha_one {c : ℝ} (hc : c ≤ (cUp 19 : ℝ)) : c ≤ 6784973 / 10 ^ 6 := by
  have : ((cUp 19 : ℚ) : ℝ) ≤ ((6784973 / 10 ^ 6 : ℚ) : ℝ) := by exact_mod_cast cUp_one_le
  push_cast at this
  linarith

/-- The stratified cap lies below `6.7814`, which lies below the certified cap at `α = 1`
(the latter keeps no Wu saving); all lie below `8`. -/
theorem cap_order :
    (6645022 / 10 ^ 6 : ℚ) < 67814 / 10 ^ 4 ∧ (67814 / 10 ^ 4 : ℚ) < 6784973 / 10 ^ 6 ∧
      (6784973 / 10 ^ 6 : ℚ) < 8 := by
  norm_num

/-! ## 7. Elementary lemmas -/

/-- Residue size of a difference of powers of `2`: `|2^μ − 2^ν| < 2^{max(μ, ν)}`. -/
theorem abs_two_pow_sub_lt (μ ν : ℕ) : |(2 : ℤ) ^ μ - 2 ^ ν| < 2 ^ max μ ν := by
  have hμ : (2 : ℤ) ^ μ ≤ 2 ^ max μ ν := pow_le_pow_right₀ (by norm_num) (le_max_left μ ν)
  have hν : (2 : ℤ) ^ ν ≤ 2 ^ max μ ν := pow_le_pow_right₀ (by norm_num) (le_max_right μ ν)
  have pμ : (0 : ℤ) < 2 ^ μ := by positivity
  have pν : (0 : ℤ) < 2 ^ ν := by positivity
  rw [abs_sub_lt_iff]
  constructor <;> linarith

theorem two_pow_sub_ne_zero {μ ν : ℕ} (h : μ ≠ ν) : (2 : ℤ) ^ μ - 2 ^ ν ≠ 0 := by
  intro h0
  apply h
  have : (2 : ℤ) ^ μ = 2 ^ ν := by linarith
  exact Nat.pow_right_injective (le_refl 2) (by exact_mod_cast this)

/-- Shell form: if `max(μ, ν) ≤ m` then `|2^μ − 2^ν| < 2^m`. -/
theorem abs_two_pow_sub_lt_of_le {μ ν m : ℕ} (h : max μ ν ≤ m) :
    |(2 : ℤ) ^ μ - 2 ^ ν| < 2 ^ m :=
  lt_of_lt_of_le (abs_two_pow_sub_lt μ ν) (pow_le_pow_right₀ (by norm_num) h)

/-- Lucas numbers `L₀ = 2`, `L₁ = 1`, `L_{n+2} = L_n + L_{n+1}`. -/
def lucas : ℕ → ℕ
  | 0 => 2
  | 1 => 1
  | (n + 2) => lucas n + lucas (n + 1)

theorem lucas_add_two (n : ℕ) : lucas (n + 2) = lucas n + lucas (n + 1) := rfl

theorem lucas_add_three_mod_two (n : ℕ) : lucas (n + 3) % 2 = lucas n % 2 := by
  have h1 : lucas (n + 3) = lucas (n + 1) + lucas (n + 2) := rfl
  have h2 : lucas (n + 2) = lucas n + lucas (n + 1) := rfl
  omega

theorem lucas_mod_two (n : ℕ) : lucas n % 2 = if n % 3 = 0 then 0 else 1 := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    match n with
    | 0 => rfl
    | 1 => rfl
    | 2 => rfl
    | n + 3 =>
      rw [lucas_add_three_mod_two, ih n (by omega), Nat.add_mod_right]

/-- `L_n` is even exactly when `3 ∣ n`. -/
theorem lucas_even_iff (n : ℕ) : 2 ∣ lucas n ↔ 3 ∣ n := by
  rw [Nat.dvd_iff_mod_eq_zero, Nat.dvd_iff_mod_eq_zero, lucas_mod_two]
  split_ifs with h <;> simp [h]

theorem lucas_pos (n : ℕ) : 0 < lucas n := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    match n with
    | 0 => decide
    | 1 => decide
    | n + 2 => rw [lucas_add_two]; have := ih n (by omega); omega

theorem lucas_lt_succ {n : ℕ} (hn : 1 ≤ n) : lucas n < lucas (n + 1) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  rw [show m + 1 + 1 = m + 2 from rfl, lucas_add_two]
  have := lucas_pos m
  omega

/-- The Lucas numbers are strictly increasing from index `1`. -/
theorem lucas_lt {r s : ℕ} (hr : 1 ≤ r) (hrs : r < s) : lucas r < lucas s := by
  induction s, hrs using Nat.le_induction with
  | base => exact lucas_lt_succ hr
  | succ s hs ih => exact ih.trans (lucas_lt_succ (by omega))

theorem lucas_le {r s : ℕ} (hr : 1 ≤ r) (hrs : r ≤ s) : lucas r ≤ lucas s := by
  rcases hrs.lt_or_eq with h | h
  · exact (lucas_lt hr h).le
  · rw [h]

/-- Residue size of a difference of Lucas numbers: for `r, s ≥ 1`,
`|L_r − L_s| < L_{max(r, s)}`, and the difference is nonzero when `r ≠ s`. -/
theorem abs_lucas_sub_lt {r s : ℕ} (hr : 1 ≤ r) (hs : 1 ≤ s) :
    |(lucas r : ℤ) - lucas s| < lucas (max r s) := by
  have h1 : lucas r ≤ lucas (max r s) := lucas_le hr (le_max_left r s)
  have h2 : lucas s ≤ lucas (max r s) := lucas_le hs (le_max_right r s)
  have p1 := lucas_pos r
  have p2 := lucas_pos s
  rw [abs_sub_lt_iff]
  constructor <;> omega

theorem lucas_sub_ne_zero {r s : ℕ} (hr : 1 ≤ r) (hs : 1 ≤ s) (h : r ≠ s) :
    (lucas r : ℤ) - lucas s ≠ 0 := by
  rcases Nat.lt_or_gt_of_ne h with h' | h'
  · have := lucas_lt hr h'; omega
  · have := lucas_lt hs h'; omega

/-- Differences within the odd class are even. -/
theorem lucas_sub_even {r s : ℕ} (hr : ¬ 3 ∣ r) (hs : ¬ 3 ∣ s) :
    (2 : ℤ) ∣ (lucas r : ℤ) - lucas s := by
  have h1 := lucas_mod_two r
  have h2 := lucas_mod_two s
  rw [if_neg (by omega)] at h1 h2
  omega

/-! ## 8. Result D: Goldbach–Linnik with `K = 6`, the weighted criterion

Write `G(α) = Σ_{ν ≤ L} e(2^ν α)` and `u = G/L`. For a weight `W(z) = w₁z + w₂z² + z³` put
`t = Σ_l w_l L^{3−l} r′_l` and `s_W = t − 2L³W(1)` on odd integers. All sizes are normalised by
`2NL⁶`. The second moment of `s_W` is split into a major-arc part and a minor-arc part. The major
arcs are priced by the singular-series averages `R_ij` of the shift families
`h = 2^{a₁} + ⋯ + 2^{a_i} − 2^{b₁} − ⋯ − 2^{b_j}`. On the minor arcs, outside a small exceptional
set, `u` lies in a polygon `D` cut out by certified large-deviation supports of `G/L`, and
`|W(u)|²` is majorised there by a polynomial `P(u) = Σ c_ij Re(u^i ū^j)`; each monomial is priced
by its own average `R_ij`. The criterion is `X(W) < W(1)²` (symmetric form, giving `K = 6`) or
`(A(3) + V₃) X(W) < W(1)²` (one-sided form, exactly six powers).

What is checked here: the exact rational value of `X(W)` from the stored data, the inequalities
that carry the real constants to these rational values, the geometry of `D` (every point of `D`
has `|u| ≤ 0.790323`, and `D` is symmetric under conjugation), and the combination steps. What
is not checked here: the positivity `P ≥ |W|²` on `D` (an adaptive cell search with explicit
rounding budget), the support certificates that define `D`, the evaluation of the singular-series
heads, and every analytic step. -/

/-! ### 8.1 Data -/

/-- The eight monomials `Re(u^i ū^j)` that occur, in the order
`(1,1), (2,0), (2,1), (3,0), (2,2), (3,1), (3,2), (3,3)`. -/
def monI : Fin 8 → ℕ := ![1, 2, 2, 3, 2, 3, 3, 3]
def monJ : Fin 8 → ℕ := ![1, 0, 1, 0, 2, 1, 2, 3]
def monD (m : Fin 8) : ℕ := monI m + monJ m

/-- The monomial `(max(l, l′), min(l, l′))` for `l, l′ ∈ {1, 2, 3}`. -/
def pairIdx : Fin 3 → Fin 3 → Fin 8 := ![![0, 2, 5], ![2, 4, 6], ![5, 6, 7]]

/-- The computed heads `Σ_{m ≤ 20000} f(m) P_m(i, j)` of the singular-series averages, with
`f(m) = Π_{p ∣ m} (p − 2)⁻¹` over odd squarefree `m` and `P_m(i, j)` the probability that `m ∣ h`
for exponents uniform modulo `ord_m(2)` (binary64 values, exact as rationals). -/
def hdS : Fin 8 → ℚ :=
  ![8710143929134613 / 2 ^ 52, 7415385745184765 / 2 ^ 52, 3182381568739741 / 2 ^ 51,
    3189782799778837 / 2 ^ 51, 7193840739605561 / 2 ^ 52, 869378914316027 / 2 ^ 49,
    6715020122234857 / 2 ^ 52, 3454186420080867 / 2 ^ 51]

/-- The computed head `Σ_{m ≤ 20000} f(m)/ord_m(2)` of `R₀`. -/
def rpartS : ℚ := 8710143929134597 / 2 ^ 52

/-- Lower value of `C₀` used on the major arcs. -/
def C0Lo : ℚ := 66016 / 10 ^ 5

/-- Upper value of the tail `Σ_{m > 20000} f(m)/ord_m(2) = R₀ − head`. -/
def tailUp : ℚ := R0Up - (rpartS - 1 / 10 ^ 10)

/-- Upper and lower values of `R_ij`: the head with a pad of `10⁻⁸`, plus the tail above. -/
def RHi (m : Fin 8) : ℚ := hdS m + 1 / 10 ^ 8 + tailUp
def RLo (m : Fin 8) : ℚ := hdS m - 1 / 10 ^ 8

/-- Upper value of the diagonal price `(1 − log P/log N)(log 2)/2` of `|u|²`. -/
def diagUp : ℚ := (5 / 9 + 1 / 10 ^ 6) * log2Up / 2

/-- Price of a positive unit of monomial `m` when the sieve constant on its shift family is at
most `B`: `½(B − 2)C₀R_ij`, plus the diagonal for `|u|²`. -/
def kpUp (B : ℚ) (m : Fin 8) : ℚ := (B - 2) * (C0Up * RHi m) / 2 + if m = 0 then diagUp else 0

/-- Price of a negative unit of monomial `m`: `C₀R_ij`. -/
def kmUp (m : Fin 8) : ℚ := C0Up * RHi m

/-- Cost of the certificate `c` at monomial `m`, with sieve constants `Bd d` by degree. -/
def costTerm (Bd : ℕ → ℚ) (c : Fin 8 → ℚ) (m : Fin 8) : ℚ :=
  max (c m) 0 * kpUp (Bd (monD m)) m + max (-c m) 0 * kmUp m

def costUp (Bd : ℕ → ℚ) (c : Fin 8 → ℚ) : ℚ := ∑ m, costTerm Bd c m

/-- Major-arc term `w_l w_{l′}(C₀R_{ll′} − 1)`: upper values when `w_l w_{l′} > 0`, lower values
otherwise. -/
def majTerm (w : Fin 3 → ℚ) (l l' : Fin 3) : ℚ :=
  if 0 < w l * w l' then w l * w l' * (C0Up * RHi (pairIdx l l') - 1)
  else w l * w l' * (C0Lo * RLo (pairIdx l l') - 1)

/-- Upper value of the major-arc part, with the diagonal `w₁² (log P/log N)(log 2)/2`. -/
def majorUp (w : Fin 3 → ℚ) : ℚ := ∑ l, ∑ l', majTerm w l l' + w 0 ^ 2 * (4 / 9) * log2Up / 2

/-- Upper value of `X(W)`. -/
def XUp (Bd : ℕ → ℚ) (w : Fin 3 → ℚ) (c : Fin 8 → ℚ) : ℚ := majorUp w + costUp Bd c

/-- `W(1) = w₁ + w₂ + w₃`. -/
def W1 (w : Fin 3 → ℚ) : ℚ := ∑ l, w l

/-- The weights `W = z³ − 0.2824z² − 0.0804z` (uniform constant) and
`W = z³ − 0.2644z² − 0.0877z` (stratified profile). -/
def wtB : Fin 3 → ℚ := ![-201 / 2500, -353 / 1250, 1]
def wtA : Fin 3 → ℚ := ![-877 / 10000, -2644 / 10000, 1]

/-- The certificates (binary64 coefficients, exact as rationals): `cB ≥ |W_B|²` and
`cA ≥ |W_A|²` use `|u|²` and `Re(u²ū)`; `c6 ≥ |u|⁶` uses `|u|²`, `Re(u²)`, `Re(u²ū)`, `Re(u³)`. -/
def cB : Fin 8 → ℚ := ![1849853870919133 / 2 ^ 54, 0, 5274524453716889 / 2 ^ 66, 0, 0, 0, 0, 0]
def cA : Fin 8 → ℚ := ![7585226071102431 / 2 ^ 56, 0, 5705321285506103 / 2 ^ 61, 0, 0, 0, 0, 0]
def c6 : Fin 8 → ℚ :=
  ![3741726103149087 / 2 ^ 55, 8486929143022997 / 2 ^ 57, 1046564518647881 / 2 ^ 52,
    1953375331242921 / 2 ^ 55, 0, 0, 0, 0]

/-- The uniform constant `6.7814` (with the `10⁻⁶` of the sieve bound), and the certified
endpoint `6.78498` at `α = 1` as an alternative. -/
def B6 : ℚ := 67814 / 10 ^ 4 + 1 / 10 ^ 6
def B6alt : ℚ := 678498 / 10 ^ 5 + 1 / 10 ^ 6

/-- The stratum endpoints rounded up at the fifth decimal, used for the profile prices. -/
def c1up6 : Fin 20 → ℚ :=
  ![646652 / 10 ^ 5, 646650 / 10 ^ 5, 646728 / 10 ^ 5, 646987 / 10 ^ 5, 647568 / 10 ^ 5,
    648763 / 10 ^ 5, 650380 / 10 ^ 5, 652050 / 10 ^ 5, 653836 / 10 ^ 5, 655677 / 10 ^ 5,
    657602 / 10 ^ 5, 659615 / 10 ^ 5, 661713 / 10 ^ 5, 663908 / 10 ^ 5, 666155 / 10 ^ 5,
    668526 / 10 ^ 5, 670984 / 10 ^ 5, 673472 / 10 ^ 5, 675982 / 10 ^ 5, 678498 / 10 ^ 5]

/-- Shell weight of stratum `q` for a family of degree `d`: `α_{q+1}^d − α_q^d`. -/
def wD (d : ℕ) (q : Fin 20) : ℚ := ((((q : ℕ) : ℚ) + 1) / 20) ^ d - (((q : ℕ) : ℚ) / 20) ^ d

/-- The shell-averaged sieve constant of degree `d`, `C₁^{(d)} = Σ_q (C₁(α_q) + 10⁻⁶) wD d q`. -/
def c1dUp (d : ℕ) : ℚ := ∑ q, (c1up6 q + 1 / 10 ^ 6) * wD d q

theorem wD_nonneg (d : ℕ) (q : Fin 20) : 0 ≤ wD d q := by
  unfold wD
  have h : ((q : ℕ) : ℚ) / 20 ≤ (((q : ℕ) : ℚ) + 1) / 20 := by linarith
  have := pow_le_pow_left₀ (by positivity) h d
  linarith

theorem cUp_le_c1up6 (q : Fin 20) : cUp q ≤ c1up6 q := by
  fin_cases q <;> norm_num [cUp, cUpNum, c1up6]

/-- A profile below the certified endpoints has shell averages below `c1dUp`. -/
theorem profile_le {C : Fin 20 → ℝ} {eps : ℝ} (hC : ∀ q, C q ≤ (cUp q : ℝ))
    (he : eps ≤ 1 / 10 ^ 6) (d : ℕ) :
    ∑ q, (C q + eps) * (wD d q : ℝ) ≤ (c1dUp d : ℝ) := by
  unfold c1dUp
  push_cast
  apply Finset.sum_le_sum
  intro q _
  apply mul_le_mul_of_nonneg_right _ (by exact_mod_cast wD_nonneg d q)
  have h1 := hC q
  have h2 : (cUp q : ℝ) ≤ (c1up6 q : ℝ) := by exact_mod_cast cUp_le_c1up6 q
  linarith

theorem c1dUp_ge_two (m : Fin 8) : 2 ≤ c1dUp (monD m) := by
  fin_cases m <;> norm_num [c1dUp, c1up6, wD, monD, monI, monJ, Fin.sum_univ_succ]

/-! ### 8.2 The polygon `D` -/

/-- Directions `θ_k ≈ kπ/36` (binary64, exact as rationals), `k = 0, …, 36`. -/
def thS : Fin 37 → ℚ :=
  ![0, 6288211335136391 / 2 ^ 56, 6288211335136391 / 2 ^ 55, 4716158501352293 / 2 ^ 54,
    6288211335136391 / 2 ^ 54, 7860264168920489 / 2 ^ 54, 4716158501352293 / 2 ^ 53,
    2751092459122171 / 2 ^ 52, 6288211335136391 / 2 ^ 53, 884279719003555 / 2 ^ 50,
    7860264168920489 / 2 ^ 53, 8646290585812537 / 2 ^ 53, 4716158501352293 / 2 ^ 52,
    2554585854899159 / 2 ^ 51, 2751092459122171 / 2 ^ 51, 2947599063345183 / 2 ^ 51,
    6288211335136391 / 2 ^ 52, 417576533973901 / 2 ^ 48, 884279719003555 / 2 ^ 49,
    233351592514827 / 2 ^ 47, 7860264168920489 / 2 ^ 52, 4126638688683257 / 2 ^ 51,
    8646290585812537 / 2 ^ 52, 4519651897129281 / 2 ^ 51, 4716158501352293 / 2 ^ 51,
    2456332552787653 / 2 ^ 50, 2554585854899159 / 2 ^ 50, 2652839157010665 / 2 ^ 50,
    2751092459122171 / 2 ^ 50, 5698691522467355 / 2 ^ 51, 2947599063345183 / 2 ^ 50,
    6091704730913379 / 2 ^ 51, 6288211335136391 / 2 ^ 51, 1621179484839851 / 2 ^ 49,
    417576533973901 / 2 ^ 47, 1719432786951357 / 2 ^ 49, 884279719003555 / 2 ^ 48]

/-- Certified supports `ĥ_k`: outside the exceptional set, `Re(e^{−iθ_k} G/L) ≤ ĥ_k`, and by
`G(−α) = conj G(α)` the same bound holds in the direction `−θ_k`. -/
def hhS : Fin 37 → ℚ :=
  ![3555904624384751 / 2 ^ 52, 7094667983148639 / 2 ^ 53, 7043356939093171 / 2 ^ 53,
    6958211350734159 / 2 ^ 53, 6839779729000309 / 2 ^ 53, 6688808437586219 / 2 ^ 53,
    813277754527141 / 2 ^ 50, 6293111504702921 / 2 ^ 53, 1512696612714593 / 2 ^ 51,
    5781131891974135 / 2 ^ 53, 1372064435366407 / 2 ^ 51, 2593916051711231 / 2 ^ 52,
    1234650841355349 / 2 ^ 51, 2375059235160681 / 2 ^ 52, 4599039530162535 / 2 ^ 53,
    8947791536279161 / 2 ^ 54, 8736488791654663 / 2 ^ 54, 8556151306266029 / 2 ^ 54,
    8401931510482831 / 2 ^ 54, 2067731209777743 / 2 ^ 52, 8160111084814213 / 2 ^ 54,
    8064985234074019 / 2 ^ 54, 1995281503599729 / 2 ^ 52, 1976392258714663 / 2 ^ 52,
    1959219618609169 / 2 ^ 52, 7775086449105709 / 2 ^ 54, 7721905866433915 / 2 ^ 54,
    1920325934992565 / 2 ^ 52, 7660128804080855 / 2 ^ 54, 7666319773432699 / 2 ^ 54,
    3849862830713559 / 2 ^ 53, 7746399861225417 / 2 ^ 54, 7793785310474315 / 2 ^ 54,
    3917621462078121 / 2 ^ 53, 3933515635533513 / 2 ^ 53, 7886914890198047 / 2 ^ 54,
    7893672957979625 / 2 ^ 54]

/-- The radius `0.790460…` (binary64) from which the cell search starts. -/
def rmaxAll : ℚ := 7119832237027061 / 2 ^ 53

/-- The polygon `D`: `Re(e^{∓iθ_k} u) ≤ ĥ_k` for `k = 0, …, 36`. Since `sin θ_k ≥ 0`, the two
half-planes of direction `±θ_k` are the one condition below. -/
def inD (u : ℂ) : Prop :=
  ∀ k : Fin 37, u.re * Real.cos (thS k) + |u.im| * Real.sin (thS k) ≤ (hhS k : ℝ)

/-- The certificate polynomial `P(u) = Σ c_ij Re(u^i ū^j)`. -/
noncomputable def Pc (c : Fin 8 → ℚ) (u : ℂ) : ℝ :=
  ∑ m, (c m : ℝ) * (u ^ monI m * (starRingEnd ℂ u) ^ monJ m).re

/-- `|W(u)|²` for `W(z) = w₁z + w₂z² + w₃z³`. -/
noncomputable def Wsq (w : Fin 3 → ℚ) (u : ℂ) : ℝ :=
  Complex.normSq ((w 0 : ℂ) * u + (w 1 : ℂ) * u ^ 2 + (w 2 : ℂ) * u ^ 3)

/-- `|u|⁶`. -/
noncomputable def Six (u : ℂ) : ℝ := Complex.normSq u ^ 3

/-- The claim of the cell search: `T ≤ P` on the part of `D` in the closed upper half-plane
within the starting radius. -/
def CellClaim (T P : ℂ → ℝ) : Prop :=
  ∀ u : ℂ, inD u → 0 ≤ u.im → ‖u‖ ≤ (rmaxAll : ℝ) → T u ≤ P u

theorem inD_conj {u : ℂ} (h : inD u) : inD (starRingEnd ℂ u) := by
  intro k
  have := h k
  simpa [Complex.conj_re, Complex.conj_im, abs_neg] using this

theorem Pc_conj (c : Fin 8 → ℚ) (u : ℂ) : Pc c (starRingEnd ℂ u) = Pc c u := by
  unfold Pc
  refine Finset.sum_congr rfl fun m _ => ?_
  congr 1
  rw [Complex.conj_conj,
    show (starRingEnd ℂ u) ^ monI m * u ^ monJ m =
      starRingEnd ℂ (u ^ monI m * (starRingEnd ℂ u) ^ monJ m) by
        simp [map_mul, map_pow]]
  exact Complex.conj_re _

theorem Wsq_conj (w : Fin 3 → ℚ) (u : ℂ) : Wsq w (starRingEnd ℂ u) = Wsq w u := by
  unfold Wsq
  rw [show (w 0 : ℂ) * starRingEnd ℂ u + (w 1 : ℂ) * (starRingEnd ℂ u) ^ 2 +
      (w 2 : ℂ) * (starRingEnd ℂ u) ^ 3 =
      starRingEnd ℂ ((w 0 : ℂ) * u + (w 1 : ℂ) * u ^ 2 + (w 2 : ℂ) * u ^ 3) by
        simp [map_add, map_mul, map_pow]]
  exact Complex.normSq_conj _

theorem Six_conj (u : ℂ) : Six (starRingEnd ℂ u) = Six u := by
  unfold Six
  rw [Complex.normSq_conj]

/-- Each direction is within `10⁻¹⁵` of `kπ/36`. -/
theorem thS_near (k : Fin 37) : |(thS k : ℝ) - ((k : ℕ) : ℝ) * Real.pi / 36| ≤ 1 / 10 ^ 15 := by
  have h1 := Real.pi_gt_d20
  have h2 := Real.pi_lt_d20
  norm_num at h1 h2
  rw [abs_le]
  fin_cases k <;> refine ⟨?_, ?_⟩ <;> norm_num [thS] <;> linarith

theorem hhS_le (k : Fin 37) : hhS k ≤ hhS 0 := by
  fin_cases k <;> norm_num [hhS]

/-- Upper value for the half-gap `π/72` between directions, plus their rounding. -/
def gapUp : ℚ := 314159265358979323847 / 10 ^ 20 / 72 + 1 / 10 ^ 15

/-- Every point of `D` in the upper half-plane has `|u| ≤ 0.790323`: take the direction `θ_k`
nearest to `arg u`, so that `|u| cos(arg u − θ_k) ≤ ĥ_k ≤ ĥ_0` with `|arg u − θ_k| ≤ gapUp`. -/
theorem norm_le_of_inD {u : ℂ} (hu : inD u) (hy : 0 ≤ u.im) : ‖u‖ ≤ 790323 / 10 ^ 6 := by
  have hφ0 : 0 ≤ Complex.arg u := Complex.arg_nonneg_iff.2 hy
  have hφπ : Complex.arg u ≤ Real.pi := Complex.arg_le_pi u
  have hpi := Real.pi_pos
  have hpi0 : Real.pi ≠ 0 := hpi.ne'
  set φ := Complex.arg u with hφdef
  set t : ℝ := 36 * φ / Real.pi + 1 / 2 with ht
  have ht0 : 0 ≤ t := by
    have : 0 ≤ 36 * φ / Real.pi := div_nonneg (by linarith) hpi.le
    linarith
  have ht1 : t ≤ 73 / 2 := by
    have : 36 * φ / Real.pi ≤ 36 := by
      rw [div_le_iff₀ hpi]
      linarith
    linarith
  have hk1 : ((⌊t⌋₊ : ℕ) : ℝ) ≤ t := Nat.floor_le ht0
  have hk2 : t < ((⌊t⌋₊ : ℕ) : ℝ) + 1 := Nat.lt_floor_add_one t
  have hk36 : ⌊t⌋₊ < 37 := by
    have : ((⌊t⌋₊ : ℕ) : ℝ) < 37 := by linarith
    exact_mod_cast this
  have e : t * (Real.pi / 36) = φ + Real.pi / 72 := by
    rw [ht]
    field_simp
    ring
  have a1 : ((⌊t⌋₊ : ℕ) : ℝ) * (Real.pi / 36) ≤ φ + Real.pi / 72 := by
    rw [← e]
    exact mul_le_mul_of_nonneg_right hk1 (by positivity)
  have a2 : φ + Real.pi / 72 < (((⌊t⌋₊ : ℕ) : ℝ) + 1) * (Real.pi / 36) := by
    rw [← e]
    exact mul_lt_mul_of_pos_right hk2 (by positivity)
  set kk : Fin 37 := ⟨⌊t⌋₊, hk36⟩
  have hθ := thS_near kk
  have hkk : ((kk : ℕ) : ℝ) = ((⌊t⌋₊ : ℕ) : ℝ) := rfl
  rw [hkk] at hθ
  have hp2 := Real.pi_lt_d20
  norm_num at hp2
  have hdiff : |φ - (thS kk : ℝ)| ≤ (gapUp : ℝ) := by
    rw [abs_le] at hθ ⊢
    unfold gapUp
    push_cast
    constructor <;> linarith
  have hc : 1 - (gapUp : ℝ) ^ 2 / 2 ≤ Real.cos (φ - (thS kk : ℝ)) := by
    have h0 := Real.one_sub_sq_div_two_le_cos (x := φ - (thS kk : ℝ))
    have hsq : (φ - (thS kk : ℝ)) ^ 2 ≤ (gapUp : ℝ) ^ 2 := by
      rw [← sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) hdiff 2
    linarith
  have hcon := hu kk
  rw [abs_of_nonneg hy] at hcon
  have hre : u.re = ‖u‖ * Real.cos φ := (Complex.norm_mul_cos_arg u).symm
  have him : u.im = ‖u‖ * Real.sin φ := (Complex.norm_mul_sin_arg u).symm
  have hcs : u.re * Real.cos (thS kk) + u.im * Real.sin (thS kk) =
      ‖u‖ * Real.cos (φ - (thS kk : ℝ)) := by
    rw [hre, him, Real.cos_sub]
    ring
  rw [hcs] at hcon
  have hh0 : (hhS kk : ℝ) ≤ (hhS 0 : ℝ) := by exact_mod_cast hhS_le kk
  have hn := norm_nonneg u
  have hnum : (hhS 0 : ℝ) ≤ 790323 / 10 ^ 6 * (1 - (gapUp : ℝ) ^ 2 / 2) := by
    have hq : (hhS 0 : ℚ) ≤ 790323 / 10 ^ 6 * (1 - gapUp ^ 2 / 2) := by norm_num [hhS, gapUp]
    have : ((hhS 0 : ℚ) : ℝ) ≤ ((790323 / 10 ^ 6 * (1 - gapUp ^ 2 / 2) : ℚ) : ℝ) := by
      exact_mod_cast hq
    push_cast at this
    exact this
  have hpos : (0 : ℝ) < 1 - (gapUp : ℝ) ^ 2 / 2 := by
    have : (0 : ℚ) < 1 - gapUp ^ 2 / 2 := by norm_num [gapUp]
    exact_mod_cast this
  have hm := mul_le_mul_of_nonneg_left hc hn
  by_contra hlt
  push Not at hlt
  have := mul_lt_mul_of_pos_right hlt hpos
  linarith

/-- The cell search covers `D`: its claim on the upper half within the starting radius gives
`T ≤ P` on all of `D`, for conjugation-invariant `T` and `P`. -/
theorem pos_on_D {T P : ℂ → ℝ} (hT : ∀ u, T (starRingEnd ℂ u) = T u)
    (hP : ∀ u, P (starRingEnd ℂ u) = P u) (hcell : CellClaim T P) :
    ∀ u, inD u → T u ≤ P u := by
  have hr : (790323 / 10 ^ 6 : ℝ) ≤ (rmaxAll : ℝ) := by
    have hq : (790323 / 10 ^ 6 : ℚ) ≤ rmaxAll := by norm_num [rmaxAll]
    have : ((790323 / 10 ^ 6 : ℚ) : ℝ) ≤ ((rmaxAll : ℚ) : ℝ) := by exact_mod_cast hq
    push_cast at this
    exact this
  intro u hu
  rcases le_total 0 u.im with hy | hy
  · exact hcell u hu hy ((norm_le_of_inD hu hy).trans hr)
  · have hu' := inD_conj hu
    have hy' : 0 ≤ (starRingEnd ℂ u).im := by rw [Complex.conj_im]; linarith
    have := hcell _ hu' hy' ((norm_le_of_inD hu' hy').trans hr)
    rwa [hT, hP] at this

/-! ### 8.3 Prices and the major arcs -/

/-- Price of a positive unit of monomial `m` with sieve constant `C` on its family. -/
noncomputable def kpR (C0 p C : ℝ) (R : Fin 8 → ℝ) (m : Fin 8) : ℝ :=
  (C - 2) * (C0 * R m) / 2 + if m = 0 then (1 - p) * Real.log 2 / 2 else 0

/-- The priced minor-arc cost of the certificate `c`, with shell-averaged constants `C1d d`. -/
noncomputable def costR (C0 p : ℝ) (R : Fin 8 → ℝ) (C1d : ℕ → ℝ) (c : Fin 8 → ℚ) : ℝ :=
  ∑ m, (max (c m : ℝ) 0 * kpR C0 p (C1d (monD m)) R m + max (-(c m : ℝ)) 0 * (C0 * R m))

/-- The major-arc part `Σ w_l w_{l′}(C₀R_{ll′} − 1) + w₁² p (log 2)/2`, `p = log P/log N`. -/
noncomputable def majorR (C0 p : ℝ) (R : Fin 8 → ℝ) (w : Fin 3 → ℚ) : ℝ :=
  ∑ l, ∑ l', (w l : ℝ) * (w l' : ℝ) * (C0 * R (pairIdx l l') - 1) +
    (w 0 : ℝ) ^ 2 * p * Real.log 2 / 2

/-- The constants and the singular-series averages of the weighted criterion. -/
structure K6Constants where
  C0 : ℝ
  R0 : ℝ
  /-- `log P / log N` for `P = N^{4/9 − ε₀}`. -/
  p : ℝ
  /-- The average `R_ij = lim L^{−d} Σ_{h ≠ 0} r_ij(h) 𝔓(h)` of monomial `m`. -/
  R : Fin 8 → ℝ
  /-- The heads `Σ_{m ≤ 20000} f(m) P_m(i, j)` and `Σ_{m ≤ 20000} f(m)/ord_m(2)`. -/
  head : Fin 8 → ℝ
  head0 : ℝ
  C0_ge : (C0Lo : ℝ) ≤ C0
  C0_le : C0 ≤ (C0Up : ℝ)
  R0_le : R0 ≤ (R0Up : ℝ)
  p_nonneg : 0 ≤ p
  p_le : p ≤ 4 / 9
  one_sub_p_le : 1 - p ≤ 5 / 9 + 1 / 10 ^ 6
  /-- The evaluation of the heads within `10⁻⁸` (and of `R₀`'s head within `10⁻¹⁰`). -/
  head_ge : ∀ m, (hdS m : ℝ) - 1 / 10 ^ 8 ≤ head m
  head_le : ∀ m, head m ≤ (hdS m : ℝ) + 1 / 10 ^ 8
  head0_ge : (rpartS : ℝ) - 1 / 10 ^ 10 ≤ head0
  /-- The power-sum singular-series average lies between its head and the head plus the tail
  `Σ_{m > 20000} f(m)/ord_m(2) = R₀ − head0`. -/
  avg_ge : ∀ m, head m ≤ R m
  avg_le : ∀ m, R m ≤ head m + (R0 - head0)

theorem RLo_nonneg (m : Fin 8) : 0 ≤ RLo m := by
  fin_cases m <;> norm_num [RLo, hdS]

theorem diagUp_nonneg : 0 ≤ diagUp := by
  unfold diagUp log2Up; positivity

namespace K6Constants

variable (K : K6Constants)

theorem R_le (m : Fin 8) : K.R m ≤ (RHi m : ℝ) := by
  have := K.avg_le m
  have := K.head_le m
  have := K.head0_ge
  have := K.R0_le
  unfold RHi tailUp
  push_cast
  linarith

theorem R_ge (m : Fin 8) : (RLo m : ℝ) ≤ K.R m := by
  have := K.avg_ge m
  have := K.head_ge m
  unfold RLo
  push_cast
  linarith

theorem C0_nonneg : 0 ≤ K.C0 :=
  le_trans (by unfold C0Lo; positivity) K.C0_ge

theorem R_nonneg (m : Fin 8) : 0 ≤ K.R m :=
  le_trans (by exact_mod_cast RLo_nonneg m) (K.R_ge m)

theorem C0R_le (m : Fin 8) : K.C0 * K.R m ≤ (C0Up : ℝ) * (RHi m : ℝ) :=
  mul_le_mul K.C0_le (K.R_le m) (K.R_nonneg m) (by unfold C0Up; positivity)

theorem C0R_ge (m : Fin 8) : (C0Lo : ℝ) * (RLo m : ℝ) ≤ K.C0 * K.R m :=
  mul_le_mul K.C0_ge (K.R_ge m) (by exact_mod_cast RLo_nonneg m) K.C0_nonneg

theorem diag_le : (1 - K.p) * Real.log 2 / 2 ≤ (diagUp : ℝ) := by
  have h1 := K.one_sub_p_le
  have h2 := K.p_le
  have hl := log_two_le
  have hl0 := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
  have : (1 - K.p) * Real.log 2 ≤ (5 / 9 + 1 / 10 ^ 6) * (log2Up : ℝ) :=
    mul_le_mul h1 hl hl0 (by norm_num)
  unfold diagUp
  push_cast
  linarith

theorem diag_nonneg : 0 ≤ (1 - K.p) * Real.log 2 / 2 := by
  have h2 := K.p_le
  have hl0 := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
  have : 0 ≤ 1 - K.p := by linarith
  positivity

theorem kp_le {C : ℝ} {B : ℚ} (hC : C ≤ (B : ℝ)) (hB : 2 ≤ B) (m : Fin 8) :
    kpR K.C0 K.p C K.R m ≤ (kpUp B m : ℝ) := by
  have hB' : (2 : ℝ) ≤ (B : ℝ) := by exact_mod_cast hB
  have h1 : (C - 2) * (K.C0 * K.R m) ≤ ((B : ℝ) - 2) * ((C0Up : ℝ) * (RHi m : ℝ)) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (mul_nonneg K.C0_nonneg (K.R_nonneg m)) (K.C0R_le m)
  unfold kpR kpUp
  split_ifs
  · push_cast
    linarith [K.diag_le]
  · push_cast
    linarith

theorem kp_nonneg {C : ℝ} (hC : 2 ≤ C) (m : Fin 8) : 0 ≤ kpR K.C0 K.p C K.R m := by
  have : 0 ≤ (C - 2) * (K.C0 * K.R m) :=
    mul_nonneg (by linarith) (mul_nonneg K.C0_nonneg (K.R_nonneg m))
  unfold kpR
  split_ifs
  · linarith [K.diag_nonneg]
  · linarith

theorem cost_le {C1d : ℕ → ℝ} {Bd : ℕ → ℚ} (hC : ∀ d, C1d d ≤ (Bd d : ℝ))
    (hB : ∀ m : Fin 8, 2 ≤ Bd (monD m)) (c : Fin 8 → ℚ) :
    costR K.C0 K.p K.R C1d c ≤ (costUp Bd c : ℝ) := by
  unfold costR costUp
  push_cast
  apply Finset.sum_le_sum
  intro m _
  unfold costTerm
  push_cast
  have h1 := K.kp_le (hC (monD m)) (hB m) m
  have h2 : K.C0 * K.R m ≤ (kmUp m : ℝ) := by unfold kmUp; push_cast; exact K.C0R_le m
  have p1 : (0 : ℝ) ≤ max (c m : ℝ) 0 := le_max_right _ _
  have p2 : (0 : ℝ) ≤ max (-(c m : ℝ)) 0 := le_max_right _ _
  exact add_le_add (mul_le_mul_of_nonneg_left h1 p1) (mul_le_mul_of_nonneg_left h2 p2)

theorem cost_nonneg {C1d : ℕ → ℝ} (hC : ∀ m : Fin 8, 2 ≤ C1d (monD m)) (c : Fin 8 → ℚ) :
    0 ≤ costR K.C0 K.p K.R C1d c := by
  unfold costR
  apply Finset.sum_nonneg
  intro m _
  have h1 := K.kp_nonneg (hC m) m
  have h2 := mul_nonneg K.C0_nonneg (K.R_nonneg m)
  have p1 : (0 : ℝ) ≤ max (c m : ℝ) 0 := le_max_right _ _
  have p2 : (0 : ℝ) ≤ max (-(c m : ℝ)) 0 := le_max_right _ _
  positivity

theorem majTerm_le (w : Fin 3 → ℚ) (l l' : Fin 3) :
    (w l : ℝ) * (w l' : ℝ) * (K.C0 * K.R (pairIdx l l') - 1) ≤ (majTerm w l l' : ℝ) := by
  unfold majTerm
  split_ifs with h
  · have hpos : (0 : ℝ) ≤ (w l : ℝ) * (w l' : ℝ) := by exact_mod_cast h.le
    have := mul_le_mul_of_nonneg_left (sub_le_sub_right (K.C0R_le (pairIdx l l')) 1) hpos
    push_cast
    linarith
  · have hneg : (w l : ℝ) * (w l' : ℝ) ≤ 0 := by exact_mod_cast not_lt.1 h
    have := mul_le_mul_of_nonpos_left (sub_le_sub_right (K.C0R_ge (pairIdx l l')) 1) hneg
    push_cast
    linarith

theorem major_le (w : Fin 3 → ℚ) : majorR K.C0 K.p K.R w ≤ (majorUp w : ℝ) := by
  have hs : ∑ l, ∑ l', (w l : ℝ) * (w l' : ℝ) * (K.C0 * K.R (pairIdx l l') - 1) ≤
      ∑ l, ∑ l', (majTerm w l l' : ℝ) :=
    Finset.sum_le_sum fun l _ => Finset.sum_le_sum fun l' _ => K.majTerm_le w l l'
  have hl0 := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
  have hpl : K.p * Real.log 2 ≤ 4 / 9 * (log2Up : ℝ) :=
    mul_le_mul K.p_le log_two_le hl0 (by norm_num)
  have hd := mul_le_mul_of_nonneg_left hpl (sq_nonneg (w 0 : ℝ))
  unfold majorR majorUp
  push_cast
  linarith

end K6Constants

/-! ### 8.4 The symmetric criterion -/

/-- The analytic inputs of the symmetric weighted criterion with weight `w` and certificate `c`,
when the shell-averaged sieve constant of degree `d` is at most `Bd d`. -/
structure WeightedK6 (Bd : ℕ → ℚ) (w : Fin 3 → ℚ) (c : Fin 8 → ℚ) extends K6Constants where
  /-- The conclusion: every sufficiently large even integer is a sum of two primes and six
  powers of `2`. -/
  Rep : Prop
  /-- `C1d d`: the sieve constant of the prime-pair bound `R(h) ≤ (C1d d + o(1)) C₀ N 𝔓(h)`,
  averaged over the shells of a degree-`d` shift family (`C1d d = C₁` for a uniform constant). -/
  C1d : ℕ → ℝ
  C1d_le : ∀ d, C1d d ≤ (Bd d : ℝ)
  /-- Normalised sizes: `Σ_odd s_W²`, its major-arc and diagonal part, and its minor-arc part
  outside the exceptional set (the exceptional set costs `o(1)`). -/
  sigma : ℝ
  majorPart : ℝ
  minor : ℝ
  /-- Parseval. -/
  decomp : sigma ≤ majorPart + minor
  /-- The major arcs and the diagonal: the averaged subtraction for `d`-fold families, the
  singular-series averages `R_ij`, and the lower bound `R₁(0) ≥ (1 − o(1)) N log P`. -/
  major_le : majorPart ≤ majorR C0 p R w
  /-- The positivity certificate: the cell search shows `|W|² ≤ P` on the upper half of `D`
  within the starting radius. -/
  cells : CellClaim (Wsq w) (Pc c)
  /-- The minor arcs: off the exceptional set `u ∈ D`, so a certificate `P ≥ |W|²` on `D` bounds
  the minor-arc part by its priced coefficients (prime-pair bound on each family, `R(h) ≥ 0` for
  negative coefficients, the diagonal for `|u|²`, zero shifts negligible). -/
  minor_le : ∀ c' : Fin 8 → ℚ, (∀ u, inD u → Wsq w u ≤ Pc c' u) → minor ≤ costR C0 p R C1d c'
  /-- The positive-part device: `Σ_odd s_W² < W(1)²` gives the representations. -/
  criterion : sigma < ((W1 w : ℚ) : ℝ) ^ 2 → Rep

namespace WeightedK6

variable {Bd : ℕ → ℚ} {w : Fin 3 → ℚ} {c : Fin 8 → ℚ} (I : WeightedK6 Bd w c)

/-- The second moment is at most the rational value `XUp`. -/
theorem sigma_le (hB : ∀ m : Fin 8, 2 ≤ Bd (monD m)) : I.sigma ≤ (XUp Bd w c : ℝ) := by
  have hpos := pos_on_D (Wsq_conj w) (Pc_conj c) I.cells
  have h1 := I.minor_le c hpos
  have h2 := I.toK6Constants.cost_le I.C1d_le hB c
  have h3 := I.major_le
  have h4 := I.toK6Constants.major_le w
  have h5 := I.decomp
  unfold XUp
  push_cast
  linarith

/-- The reduction: `XUp < W(1)²` gives the conclusion. -/
theorem rep (hB : ∀ m : Fin 8, 2 ≤ Bd (monD m)) (hX : XUp Bd w c < W1 w ^ 2) : I.Rep := by
  apply I.criterion
  have h := I.sigma_le hB
  have hX' : ((XUp Bd w c : ℚ) : ℝ) < ((W1 w ^ 2 : ℚ) : ℝ) := by exact_mod_cast hX
  push_cast at hX'
  linarith

end WeightedK6

/-- The exact value of `X(W_B)` at the uniform constant `6.7814`. -/
theorem XB_eq : XUp (fun _ => B6) wtB cB =
    145562334009752985069325037307385493764938657115501597252257 /
      405648192073033408478945025720320000000000000000000000000000 := by
  simp [XUp, majorUp, costUp, costTerm, majTerm, kpUp, kmUp, RHi, RLo, tailUp, diagUp, hdS,
    rpartS, R0Up, C0Up, C0Lo, log2Up, wtB, cB, pairIdx, B6, Fin.sum_univ_succ,
    max_def]
  norm_num

/-- `S₂ = X(W_B)/W_B(1)²`, exactly. -/
theorem S2_eq : XUp (fun _ => B6) wtB cB / W1 wtB ^ 2 =
    48520778003250995023108345769128497921646219038500532417419 /
      54900945544850194986303272830621030809600000000000000000000 := by
  rw [XB_eq]
  norm_num [W1, wtB, Fin.sum_univ_succ]

theorem S2_le : XUp (fun _ => B6) wtB cB / W1 wtB ^ 2 ≤ 883788 / 10 ^ 6 := by
  rw [S2_eq]
  norm_num

theorem S2_margin : 116212343 / 10 ^ 9 ≤ 1 - XUp (fun _ => B6) wtB cB / W1 wtB ^ 2 := by
  rw [S2_eq]
  norm_num

theorem XB_lt : XUp (fun _ => B6) wtB cB < W1 wtB ^ 2 := by
  rw [XB_eq]
  norm_num [W1, wtB, Fin.sum_univ_succ]

/-- **Result D** (`K = 6`, uniform constant `6.7814`). -/
theorem WeightedK6.rep_uniform (I : WeightedK6 (fun _ => B6) wtB cB) : I.Rep :=
  I.rep (fun _ => by norm_num [B6]) XB_lt

/-- The same certificate with the certified endpoint `6.78498` at `α = 1`. -/
theorem S2alt_le : XUp (fun _ => B6alt) wtB cB / W1 wtB ^ 2 ≤ 884367 / 10 ^ 6 := by
  simp [XUp, majorUp, costUp, costTerm, majTerm, kpUp, kmUp, RHi, RLo, tailUp, diagUp, hdS,
    rpartS, R0Up, C0Up, C0Lo, log2Up, wtB, cB, pairIdx, B6alt, W1,
    Fin.sum_univ_succ, max_def]
  norm_num

theorem cUp_one_le_B6alt : cUp 19 + 1 / 10 ^ 6 ≤ B6alt := by
  simp [cUp, cUpNum, B6alt]
  norm_num

theorem WeightedK6.rep_uniform_certified (I : WeightedK6 (fun _ => B6alt) wtB cB) : I.Rep := by
  refine I.rep (fun _ => by norm_num [B6alt]) ?_
  have h := S2alt_le
  have hW : (0 : ℚ) < W1 wtB ^ 2 := by norm_num [W1, wtB, Fin.sum_univ_succ]
  rw [div_le_iff₀ hW] at h
  linarith

/-- The exact value of `X(W_A)` with the stratified profile. -/
theorem XA_eq : XUp c1dUp wtA cA =
    1148348400593535521802937084585394317575230565491880048179 /
      3169126500570573503741758013440000000000000000000000000000 := by
  simp [XUp, majorUp, costUp, costTerm, majTerm, kpUp, kmUp, RHi, RLo, tailUp, diagUp, hdS,
    rpartS, R0Up, C0Up, C0Lo, log2Up, wtA, cA, pairIdx, monD, monI, monJ, c1dUp, c1up6, wD,
    Fin.sum_univ_succ, max_def]
  norm_num

/-- `S₁ = X(W_A)/W_A(1)²`, exactly. -/
theorem S1_eq : XUp c1dUp wtA cA / W1 wtA ^ 2 =
    1148348400593535521802937084585394317575230565491880048179 /
      1330318206992377155894829262454548070400000000000000000000 := by
  rw [XA_eq]
  norm_num [W1, wtA, Fin.sum_univ_succ]

theorem S1_le : XUp c1dUp wtA cA / W1 wtA ^ 2 ≤ 863214 / 10 ^ 6 := by
  rw [S1_eq]
  norm_num

theorem XA_lt : XUp c1dUp wtA cA < W1 wtA ^ 2 := by
  rw [XA_eq]
  norm_num [W1, wtA, Fin.sum_univ_succ]

/-- **Result D** with the stratified profile (symmetric form). -/
theorem WeightedK6.rep_profile (I : WeightedK6 c1dUp wtA cA) : I.Rep :=
  I.rep c1dUp_ge_two XA_lt

/-! ### 8.5 The one-sided criterion: exactly six powers -/

/-- `A(3) + V₃` at its upper values: `A(3) = C₀R₃₃ − 1` and `V₃` the priced cost of `c6`. -/
def ms3Up : ℚ := C0Up * RHi 7 - 1 + costUp c1dUp c6

/-- The analytic inputs of the one-sided criterion with the profile. -/
structure OneSidedK6 extends WeightedK6 c1dUp wtA cA where
  /-- The conclusion: every sufficiently large even integer is a sum of two primes and exactly
  six powers of `2`. -/
  RepExact : Prop
  /-- Normalised `Σ r′₃² − 1` and its minor-arc part for `|u|⁶`. -/
  ms3 : ℝ
  minor6 : ℝ
  /-- The positivity certificate `|u|⁶ ≤ P₆` from the cell search. -/
  cells6 : CellClaim Six (Pc c6)
  minor6_le : ∀ c' : Fin 8 → ℚ, (∀ u, inD u → Six u ≤ Pc c' u) → minor6 ≤ costR C0 p R C1d c'
  /-- The mean square of `r′₃`: major arcs `C₀R₃₃ − 1 = A(3)` plus the minor arcs. -/
  ms3_le : ms3 ≤ C0 * R 7 - 1 + minor6
  /-- The one-sided criterion (Cauchy–Schwarz): `Σ r′₃² ≤ 1 + a`, `Σ s_W² ≤ x` and
  `a x < W(1)²` give the representations. -/
  oneSided : ∀ a x : ℝ, ms3 ≤ a → sigma ≤ x → 0 ≤ a → 0 ≤ x →
    a * x < ((W1 wtA : ℚ) : ℝ) ^ 2 → RepExact

/-- `Q₁ = (A(3) + V₃) X(W_A)/W_A(1)²`, exactly. -/
theorem Q1_eq : ms3Up * XUp c1dUp wtA cA / W1 wtA ^ 2 =
    509307476091934610652356943750114817827273929318130816289878884469955602429789277637358407333493435025874255110193 /
      526993335496384007899503568402247695459236151262035570774111158272000000000000000000000000000000000000000000000000 := by
  rw [XA_eq]
  simp [ms3Up, costUp, costTerm, kpUp, kmUp, RHi, tailUp, diagUp, hdS, rpartS, R0Up, C0Up,
    log2Up, c6, monD, monI, monJ, c1dUp, c1up6, wD, W1, wtA, Fin.sum_univ_succ, max_def]
  norm_num

theorem Q1_le : ms3Up * XUp c1dUp wtA cA / W1 wtA ^ 2 ≤ 966441 / 10 ^ 6 := by
  rw [Q1_eq]
  norm_num

namespace OneSidedK6

variable (I : OneSidedK6)

/-- **Result D′**: exactly six powers of `2`, from the one-sided criterion. -/
theorem rep : I.RepExact := by
  have hsig := I.toWeightedK6.sigma_le c1dUp_ge_two
  have hpos := pos_on_D Six_conj (Pc_conj c6) I.cells6
  have h1 := I.minor6_le c6 hpos
  have h2 := I.toK6Constants.cost_le I.C1d_le c1dUp_ge_two c6
  have h3 := I.toK6Constants.C0R_le 7
  have h4 := I.ms3_le
  have hms : I.ms3 ≤ (ms3Up : ℝ) := by
    unfold ms3Up
    push_cast
    linarith
  have hb0 : (0 : ℚ) ≤ ms3Up := by
    have := Q1_eq
    have hW : (0 : ℚ) < W1 wtA ^ 2 := by norm_num [W1, wtA, Fin.sum_univ_succ]
    have hX : (0 : ℚ) < XUp c1dUp wtA cA := by rw [XA_eq]; norm_num
    by_contra hneg
    push Not at hneg
    have : ms3Up * XUp c1dUp wtA cA / W1 wtA ^ 2 < 0 :=
      div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hneg hX) hW
    rw [Q1_eq] at this
    norm_num at this
  have hX0 : (0 : ℚ) ≤ XUp c1dUp wtA cA := by rw [XA_eq]; norm_num
  have hlt : ms3Up * XUp c1dUp wtA cA < W1 wtA ^ 2 := by
    have h := Q1_le
    have hW : (0 : ℚ) < W1 wtA ^ 2 := by norm_num [W1, wtA, Fin.sum_univ_succ]
    rw [div_le_iff₀ hW] at h
    linarith
  refine I.oneSided _ _ hms hsig (by exact_mod_cast hb0) (by exact_mod_cast hX0) ?_
  exact_mod_cast hlt

end OneSidedK6

/-! ## 9. Result E: Goldbach–Linnik with `K = 6` by the Johnston–Trudgian criterion

The criterion of §3 is used with `K = 6`, `i = j = 3`. With `B₃ = A(3) + C̄₂′c₁⁴` and
`C̄₂′ = ½(C̄₁ − 2)R₀C₀ + (1 − p)(log 2)/2`, its left-hand side is `√B₃ · √B₃`, and the condition
is `B₃² < 1`. Here `p = log P/log N` for the major-arc parameter `P`, selected with
`p ≥ 4/9 − 2·10⁻⁹`. The large-deviation constant is `c₁ = 0.743399`: it is admissible in the
mean-square bound once the exceptional set `E = {α ∈ 𝔪 : |G(α)| > c₁L}` carries
`∫_E |S|² ≤ N^{0.98 + o(1)}`, an estimate that uses no pointwise bound for `S` on the minor arcs.
The averaged sieve constant comes from the two-point grid `{183/200, 1}` with the classical
exceptional-eigenvalue exponent `1/2`: `C̄₁ ≤ C₁(α₁)α₁² + C₁(1)(1 − α₁²) ≤ 6.749476`.

What is checked here: `log 2 ∈ [0.69314718055, 0.69314718056]`; the grid average from the two
certified endpoints; `B₃² ≤ 0.999990694787` in exact rational arithmetic, with the upper end of
that enclosure for `log 2`, as a bound monotone in each of
`C̄₁, c₁, A(3), R₀, C₀, p` and `log 2` over the stated ranges; and the combination step. What is
not checked here: the interval computation of the two endpoints, the exceptional-set estimate,
the major-arc asymptotics, and the criterion itself. -/

/-! ### 9.1 A sharper enclosure of `log 2` -/

/-- Upper value for `log 2` used in Result E. -/
def log2Up' : ℚ := 69314718056 / 10 ^ 11

/-- `log 2 ≤ 0.69314718056`, from forty-eight terms of the series `−log(1 − x) = Σ xⁿ/n` at
`x = 1/2` (remainder at most `2⁻⁴⁸`). -/
theorem log_two_le' : Real.log 2 ≤ (log2Up' : ℝ) := by
  have t : |(2⁻¹ : ℝ)| = 2⁻¹ := by rw [abs_of_pos]; norm_num
  have z := Real.abs_log_sub_add_sum_range_le (show |(2⁻¹ : ℝ)| < 1 by rw [t]; norm_num) 48
  rw [t] at z
  rw [show (1 : ℝ) - 2⁻¹ = 2⁻¹ by norm_num, Real.log_inv] at z
  have h := (abs_le.1 z).1
  simp only [sum_range_succ, sum_range_zero] at h
  norm_num at h
  unfold log2Up'
  push_cast
  linarith

/-- Lower value for `log 2`. -/
def log2Lo' : ℚ := 69314718055 / 10 ^ 11

/-- `log 2 ≥ 0.69314718055`, from the same forty-eight terms. Together with `log_two_le'`,
`log 2 ∈ [0.69314718055, 0.69314718056]`. -/
theorem log_two_ge' : (log2Lo' : ℝ) ≤ Real.log 2 := by
  have t : |(2⁻¹ : ℝ)| = 2⁻¹ := by rw [abs_of_pos]; norm_num
  have z := Real.abs_log_sub_add_sum_range_le (show |(2⁻¹ : ℝ)| < 1 by rw [t]; norm_num) 48
  rw [t] at z
  rw [show (1 : ℝ) - 2⁻¹ = 2⁻¹ by norm_num, Real.log_inv] at z
  have h := (abs_le.1 z).2
  simp only [sum_range_succ, sum_range_zero] at h
  norm_num at h
  unfold log2Lo'
  push_cast
  linarith

theorem log2Up'_le : log2Up' ≤ log2Up := by norm_num [log2Up', log2Up]

/-! ### 9.2 The bracket `B₃` -/

/-- The values of Result E: `C̄₁ = 6.749476`, `c₁ = 0.743399`, `A(3) ≤ 0.013598`, and the lower
end `4/9 − 2·10⁻⁹` of `p`. -/
def cbarE : ℚ := 6749476 / 10 ^ 6
def c1E : ℚ := 743399 / 10 ^ 6
def A3E : ℚ := 13598 / 10 ^ 6
def pLoE : ℚ := 4 / 9 - 2 / 10 ^ 9

/-- Rational upper value of `C̄₂′` when `C̄₁ ≤ B`, `p ≥ p₀` and `log 2 ≤ λ`. -/
def c2E (B p0 lam : ℚ) : ℚ := (B - 2) / 2 * R0Up * C0Up + (1 - p0) * lam / 2

/-- Rational upper value of `B₃ = A(3) + C̄₂′c₁⁴` when moreover `c₁ ≤ c`. -/
def b3E (B c p0 lam : ℚ) : ℚ := A3E + c2E B p0 lam * c ^ 4

theorem c2E_nonneg {B p0 lam : ℚ} (hB : 2 ≤ B) (hp : p0 ≤ 1) (hl : 0 ≤ lam) :
    0 ≤ c2E B p0 lam := by
  have h1 : (0 : ℚ) ≤ B - 2 := by linarith
  have h2 : (0 : ℚ) ≤ 1 - p0 := by linarith
  unfold c2E R0Up C0Up
  positivity

/-- **The product of Result E**: `B₃² ≤ 0.999990694787`. -/
theorem b3E_sq_le : b3E cbarE c1E pLoE log2Up' ^ 2 ≤ 999990694787 / 10 ^ 12 := by
  norm_num [b3E, c2E, cbarE, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

/-- The value `0.999990694787` is the product rounded up at the twelfth decimal. -/
theorem b3E_sq_gt : 999990694786 / 10 ^ 12 < b3E cbarE c1E pLoE log2Up' ^ 2 := by
  norm_num [b3E, c2E, cbarE, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

theorem b3E_le : b3E cbarE c1E pLoE log2Up' ≤ 999995347383 / 10 ^ 12 := by
  norm_num [b3E, c2E, cbarE, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

theorem b3E_nonneg : 0 ≤ b3E cbarE c1E pLoE log2Up' := by
  norm_num [b3E, c2E, cbarE, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

theorem b3E_lt_one : b3E cbarE c1E pLoE log2Up' < 1 :=
  lt_of_le_of_lt b3E_le (by norm_num)

/-- With the coarser `log 2 ≤ 0.6931471806` of §3 the product is at most `0.999990694793`. -/
theorem b3E_sq_le_log2Up : b3E cbarE c1E pLoE log2Up ^ 2 ≤ 999990694793 / 10 ^ 12 := by
  norm_num [b3E, c2E, cbarE, c1E, pLoE, log2Up, A3E, R0Up, C0Up]

/-- At `p = 4/9` the product is at most `0.999990694363`. -/
theorem b3E_sq_le_four_ninths : b3E cbarE c1E (4 / 9) log2Up' ^ 2 ≤ 999990694363 / 10 ^ 12 := by
  norm_num [b3E, c2E, cbarE, c1E, log2Up', A3E, R0Up, C0Up]

/-- The criterion still holds with `p ≥ 4/9 − 4.3957579·10⁻⁵`. -/
theorem b3E_p_slack : b3E cbarE c1E (4 / 9 - 43957579 / 10 ^ 12) log2Up' < 1 := by
  norm_num [b3E, c2E, cbarE, c1E, log2Up', A3E, R0Up, C0Up]

/-- The criterion holds for every `C̄₁ ≤ 6.749499`, and fails at `6.7495` with these constants. -/
theorem b3E_cbar_threshold : b3E (6749499 / 10 ^ 6) c1E pLoE log2Up' < 1 := by
  norm_num [b3E, c2E, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

theorem b3E_cbar_above : 1 < b3E (6749500 / 10 ^ 6) c1E pLoE log2Up' := by
  norm_num [b3E, c2E, c1E, pLoE, log2Up', A3E, R0Up, C0Up]

/-- With `c₁ = 0.7434` the criterion fails at `C̄₁ = 6.749476`, so `c₁` cannot be raised in the
sixth decimal. -/
theorem b3E_c1_above : 1 < b3E cbarE (743400 / 10 ^ 6) pLoE log2Up' := by
  norm_num [b3E, c2E, cbarE, pLoE, log2Up', A3E, R0Up, C0Up]

/-- `B₃ = A(3) + C̄₂′c₁⁴`. -/
noncomputable def bracket3 (A3 c1 c2 : ℝ) : ℝ := A3 + c2 * c1 ^ 4

/-- The left-hand side of the criterion at `K = 6`, `i = j = 3`: `√B₃ · √B₃`. -/
noncomputable def jtLHS6 (A3 c1 c2 : ℝ) : ℝ :=
  Real.sqrt (bracket3 A3 c1 c2) * Real.sqrt (bracket3 A3 c1 c2)

/-- The constants of the criterion at `K = 6`, with the ranges used. -/
structure JTConstants6 where
  c1 : ℝ
  A3 : ℝ
  R0 : ℝ
  C0 : ℝ
  /-- `log P / log N` for the major-arc parameter `P`. -/
  p : ℝ
  c1_nonneg : 0 ≤ c1
  c1_le : c1 ≤ (c1E : ℝ)
  A3_le : A3 ≤ (A3E : ℝ)
  R0_nonneg : 0 ≤ R0
  R0_le : R0 ≤ (R0Up : ℝ)
  C0_nonneg : 0 ≤ C0
  C0_le : C0 ≤ (C0Up : ℝ)
  p_ge : (pLoE : ℝ) ≤ p

namespace JTConstants6

variable (K : JTConstants6)

/-- `C̄₂′` is monotone in `C̄₁`, `R₀`, `C₀`, `1 − p` and `log 2`. -/
theorem c2bar_le {Cbar : ℝ} {B p0 lam : ℚ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ))
    (hp : (p0 : ℝ) ≤ K.p) (hp1 : p0 ≤ 1) (hl : Real.log 2 ≤ (lam : ℝ)) :
    c2bar Cbar K.R0 K.C0 (1 - K.p) ≤ (c2E B p0 lam : ℝ) := by
  have hB' : (2 : ℝ) ≤ (B : ℝ) := by exact_mod_cast hB
  have hp1' : (p0 : ℝ) ≤ 1 := by exact_mod_cast hp1
  have hRC : K.R0 * K.C0 ≤ (R0Up : ℝ) * (C0Up : ℝ) :=
    mul_le_mul K.R0_le K.C0_le K.C0_nonneg (by unfold R0Up; positivity)
  have h1 : (Cbar - 2) * (K.R0 * K.C0) ≤ ((B : ℝ) - 2) * ((R0Up : ℝ) * (C0Up : ℝ)) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (mul_nonneg K.R0_nonneg K.C0_nonneg) hRC
  have h2 : (1 - K.p) * Real.log 2 ≤ (1 - (p0 : ℝ)) * (lam : ℝ) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (Real.log_nonneg (by norm_num)) hl
  unfold c2bar c2E
  push_cast
  nlinarith [h1, h2]

/-- `B₃` is monotone in every input: `C̄₁ ≤ B`, `c₁ ≤ c`, `A(3)`, `R₀`, `C₀`, `p ≥ p₀` and
`log 2 ≤ λ`. -/
theorem bracket3_le {Cbar : ℝ} {B c p0 lam : ℚ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ))
    (hc : K.c1 ≤ (c : ℝ)) (hp : (p0 : ℝ) ≤ K.p) (hp1 : p0 ≤ 1) (hl : Real.log 2 ≤ (lam : ℝ)) :
    bracket3 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) ≤ (b3E B c p0 lam : ℝ) := by
  have hc2 := K.c2bar_le hB hC hp hp1 hl
  have hlam : (0 : ℚ) ≤ lam := by
    have : (0 : ℝ) ≤ (lam : ℝ) := le_trans (Real.log_nonneg (by norm_num)) hl
    exact_mod_cast this
  have h0 : (0 : ℝ) ≤ (c2E B p0 lam : ℝ) := by exact_mod_cast c2E_nonneg hB hp1 hlam
  have hpow : K.c1 ^ 4 ≤ (c : ℝ) ^ 4 := pow_le_pow_left₀ K.c1_nonneg hc 4
  have h := mul_le_mul_of_le_of_le' hc2 h0 (pow_nonneg K.c1_nonneg 4) hpow
  have hA := K.A3_le
  unfold bracket3 b3E
  push_cast
  linarith

/-- `B₃ ≤ 0.999995347383` for every `C̄₁ ≤ 6.749476`. -/
theorem bracket3_le_cert {Cbar : ℝ} (hC : Cbar ≤ (cbarE : ℝ)) :
    bracket3 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) ≤ (b3E cbarE c1E pLoE log2Up' : ℝ) :=
  K.bracket3_le (by norm_num [cbarE]) hC K.c1_le K.p_ge (by norm_num [pLoE]) log_two_le'

/-- `B₃ ≥ 0` when `A(3) ≥ 0`, `C̄₁ ≥ 2` and `p ≤ 1`. -/
theorem bracket3_nonneg {Cbar : ℝ} (hA : 0 ≤ K.A3) (hC : 2 ≤ Cbar) (hp : K.p ≤ 1) :
    0 ≤ bracket3 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) := by
  have hl := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
  have h1 : 0 ≤ (Cbar - 2) / 2 * K.R0 * K.C0 :=
    mul_nonneg (mul_nonneg (by linarith) K.R0_nonneg) K.C0_nonneg
  have h2 : 0 ≤ (1 - K.p) * Real.log 2 / 2 :=
    div_nonneg (mul_nonneg (by linarith) hl) (by norm_num)
  have h3 := mul_nonneg (add_nonneg h1 h2) (pow_nonneg K.c1_nonneg 4)
  unfold bracket3 c2bar
  linarith

/-- **The product**: `B₃² ≤ 0.999990694787 < 1` for every `C̄₁ ≤ 6.749476` (with `B₃ ≥ 0`). -/
theorem bracket3_sq_le {Cbar : ℝ} (hC : Cbar ≤ (cbarE : ℝ))
    (h0 : 0 ≤ bracket3 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p))) :
    bracket3 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) ^ 2 ≤ 999990694787 / 10 ^ 12 := by
  have h := K.bracket3_le_cert hC
  have hq : ((b3E cbarE c1E pLoE log2Up' ^ 2 : ℚ) : ℝ) ≤ ((999990694787 / 10 ^ 12 : ℚ) : ℝ) := by
    exact_mod_cast b3E_sq_le
  push_cast at hq
  exact (pow_le_pow_left₀ h0 h 2).trans hq

/-- The criterion's left-hand side is at most the rational upper value of `B₃`. -/
theorem jtLHS6_le {Cbar : ℝ} (hC : Cbar ≤ (cbarE : ℝ)) :
    jtLHS6 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) ≤ (b3E cbarE c1E pLoE log2Up' : ℝ) := by
  have h := K.bracket3_le_cert hC
  have hb : (0 : ℝ) ≤ (b3E cbarE c1E pLoE log2Up' : ℝ) := by exact_mod_cast b3E_nonneg
  have hs := Real.sqrt_le_sqrt h
  unfold jtLHS6
  calc _ ≤ Real.sqrt (b3E cbarE c1E pLoE log2Up' : ℝ) *
        Real.sqrt (b3E cbarE c1E pLoE log2Up' : ℝ) :=
        mul_le_mul hs hs (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    _ = _ := Real.mul_self_sqrt hb

/-- The criterion `LHS < 1` at `K = 6` for every `C̄₁ ≤ 6.749476`. -/
theorem jtLHS6_lt_one {Cbar : ℝ} (hC : Cbar ≤ (cbarE : ℝ)) :
    jtLHS6 K.A3 K.c1 (c2bar Cbar K.R0 K.C0 (1 - K.p)) < 1 := by
  have h := K.jtLHS6_le hC
  have hq : ((b3E cbarE c1E pLoE log2Up' : ℚ) : ℝ) < 1 := by exact_mod_cast b3E_lt_one
  linarith

end JTConstants6

/-! ### 9.3 The classical grid `{183/200, 1}` -/

/-- The certified upper endpoint of the sieve constant at `α = 0.915 + 10⁻⁹` with the
exceptional-eigenvalue exponent `1/2` (binary64, exact as a rational). The level decreases in
`α`, so it bounds the constant on all shifts `0 < |h| < N^{183/200}`. -/
def cCl1 : ℚ := 7591463600616147 / 2 ^ 50

/-- `α₁ = 183/200`. -/
def alCl : ℚ := 183 / 200

/-- Upper endpoints on the two strata `0 < |h| < N^{α₁}` and `N^{α₁} ≤ |h| < N`. At `α = 1` the
two exponents give the same level, so the endpoint `cUp 19` of §1 holds. -/
def cClUp : Fin 2 → ℚ := ![cCl1, cUp 19]

/-- Weights `α₁²` and `1 − α₁²` of the two strata under the `2α` law. -/
def wCl : Fin 2 → ℚ := ![alCl ^ 2, 1 - alCl ^ 2]

/-- The grid average of the two endpoints. -/
def cbarClUp : ℚ := ∑ j, cClUp j * wCl j

theorem wCl_nonneg (j : Fin 2) : 0 ≤ wCl j := by
  fin_cases j <;> norm_num [wCl, alCl]

theorem sum_wCl : ∑ j, wCl j = 1 := by
  simp [Fin.sum_univ_succ, wCl]

theorem cbarClUp_le : cbarClUp ≤ cbarE := by
  simp [cbarClUp, cClUp, wCl, cCl1, alCl, cUp, cUpNum, cbarE, Fin.sum_univ_succ]
  norm_num

/-- The grid average exceeds `6.749475`, so `6.749476` is it rounded up at the sixth decimal. -/
theorem cbarClUp_gt : 6749475 / 10 ^ 6 < cbarClUp := by
  simp [cbarClUp, cClUp, wCl, cCl1, alCl, cUp, cUpNum, Fin.sum_univ_succ]
  norm_num

/-- Any constants below the two endpoints have grid average at most `6.749476`. -/
theorem classical_average_le {C : Fin 2 → ℝ} (hC : ∀ j, C j ≤ (cClUp j : ℝ)) :
    ∑ j, C j * (wCl j : ℝ) ≤ (cbarE : ℝ) := by
  have h1 : ∑ j, C j * (wCl j : ℝ) ≤ ∑ j, (cClUp j : ℝ) * (wCl j : ℝ) :=
    Finset.sum_le_sum fun j _ =>
      mul_le_mul_of_nonneg_right (hC j) (by exact_mod_cast wCl_nonneg j)
  have h2 : ((∑ j, cClUp j * wCl j : ℚ) : ℝ) ≤ ((cbarE : ℚ) : ℝ) := by
    have := cbarClUp_le
    unfold cbarClUp at this
    exact_mod_cast this
  push_cast at h2
  linarith

/-! ### 9.4 The reduction -/

/-- The analytic inputs of Result E, as hypotheses. The sizes `minor`, `diag`, `major` and
`shell` are normalised by `2NL²`, as in §4. -/
structure GoldbachLinnikK6 extends JTConstants6 where
  /-- The conclusion: every sufficiently large even integer is a sum of two primes and six
  powers of `2`. -/
  Rep : Prop
  /-- `Admissible c`: for `E_c = {α ∈ 𝔪 : |G(α)| > cL}`, `∫_{E_c} |S(α)|² dα ≤ N^{0.98 + o(1)}`. -/
  Admissible : ℝ → Prop
  /-- `MeanSquare c`: for every `ε > 0` and all large `N`,
  `Σ_{n ≤ N} r′₃(n)² ≤ 2NL⁶(1 + A(3) + c c₁⁴ + ε)`. -/
  MeanSquare : ℝ → Prop
  /-- `PairBound j c`: for every `ε′ > 0` and all large `N`,
  `#{p ≤ N : p + h prime} ≤ (c + ε′) C₀ N (log N)⁻² 𝔓(h)` for all shifts `h` of stratum `j`
  (`0 < |h| < N^{α₁}` for `j = 0`, `N^{α₁} ≤ |h| < N` for `j = 1`). -/
  PairBound : Fin 2 → ℝ → Prop
  /-- The sieve constants of the two strata. -/
  C : Fin 2 → ℝ
  minor : ℝ
  diag : ℝ
  major : ℝ
  shell : Fin 2 → ℝ
  /-- (L) The linear-sieve level, uniform in residues of size `x^α`, with the classical
  exceptional-eigenvalue exponent, gives the prime-pair bound on stratum `j`. -/
  level : ∀ j, PairBound j (C j)
  /-- The certified enclosures of the two sieve constants. -/
  certified : ∀ j, C j ≤ (cClUp j : ℝ)
  /-- (PR) The Parseval decomposition of the minor-arc integral. -/
  decomp : minor ≤ diag + ∑ j, shell j - major
  /-- (PR) The shell bound: stratum `j` carries the share `wCl j` of `Σ 𝔓(h) ∼ R₀L²`. -/
  shell_le : ∀ j c, PairBound j c → shell j ≤ c * (wCl j : ℝ) * C0 * R0 / 2
  /-- (PR) The major arcs at the selected `P = N^p`: the diagonal, from the prime number theorem
  and `R₁(0) ≥ (1 − o(1)) N log P`, and the averaged subtraction
  `Σ_{μ≠ν} R₁(2^μ − 2^ν) ∼ 2C₀R₀NL²`. -/
  majorArcs : diag ≤ (1 - p) * Real.log 2 / 2 ∧ C0 * R0 ≤ major
  /-- The exceptional-set estimate at `c₁`. -/
  exceptional : Admissible c1
  /-- The mean-square lemma: when `c₁` is admissible, the minor-arc bound gives the mean-square
  bound. -/
  meanSquare : Admissible c1 → ∀ c, minor ≤ c → MeanSquare c
  /-- (JT) The criterion at `K = 6`, `i = j = 3`. -/
  jt : ∀ c, MeanSquare c → jtLHS6 A3 c1 c < 1 → Rep

namespace GoldbachLinnikK6

variable (I : GoldbachLinnikK6)

/-- The grid-averaged sieve constant `C̄₁ = C₀′α₁² + C₁′(1 − α₁²)`. -/
noncomputable def Cbar : ℝ := ∑ j, I.C j * (wCl j : ℝ)

theorem Cbar_le : I.Cbar ≤ (cbarE : ℝ) := classical_average_le I.certified

/-- The averaged mean-square lemma: the minor-arc integral is at most `C̄₂′`. -/
theorem minor_le : I.minor ≤ c2bar I.Cbar I.R0 I.C0 (1 - I.p) := by
  have hs : ∑ j, I.shell j ≤ ∑ j, I.C j * (wCl j : ℝ) * I.C0 * I.R0 / 2 :=
    Finset.sum_le_sum fun j _ => I.shell_le j (I.C j) (I.level j)
  have he : ∑ j, I.C j * (wCl j : ℝ) * I.C0 * I.R0 / 2 = I.Cbar * I.C0 * I.R0 / 2 := by
    unfold Cbar
    rw [Finset.sum_mul, Finset.sum_mul, Finset.sum_div]
  have := I.decomp
  have := I.majorArcs.1
  have := I.majorArcs.2
  unfold c2bar
  nlinarith

/-- **Result E.** The hypotheses give the conclusion. -/
theorem rep : I.Rep :=
  I.jt _ (I.meanSquare I.exceptional _ I.minor_le) (I.toJTConstants6.jtLHS6_lt_one I.Cbar_le)

/-- With the same hypotheses, the left-hand side is at most `0.999995347383`. -/
theorem lhs_le : jtLHS6 I.A3 I.c1 (c2bar I.Cbar I.R0 I.C0 (1 - I.p)) ≤ 999995347383 / 10 ^ 12 := by
  have h := I.toJTConstants6.jtLHS6_le I.Cbar_le
  have hq : ((b3E cbarE c1E pLoE log2Up' : ℚ) : ℝ) ≤ ((999995347383 / 10 ^ 12 : ℚ) : ℝ) := by
    exact_mod_cast b3E_le
  push_cast at hq
  linarith

/-- With the same hypotheses, `B₃² ≤ 0.999990694787` when `A(3) ≥ 0`, `C̄₁ ≥ 2` and `p ≤ 1`. -/
theorem bracket3_sq_le (hA : 0 ≤ I.A3) (h2 : 2 ≤ I.Cbar) (hp : I.p ≤ 1) :
    bracket3 I.A3 I.c1 (c2bar I.Cbar I.R0 I.C0 (1 - I.p)) ^ 2 ≤ 999990694787 / 10 ^ 12 :=
  I.toJTConstants6.bracket3_sq_le I.Cbar_le (I.toJTConstants6.bracket3_nonneg hA h2 hp)

end GoldbachLinnikK6

/-! ## 10. Result F: Goldbach–Linnik with `K = 5`, a hybrid weighted criterion

Let `G(α) = Σ_{ν ≤ L} e(2^ν α)`, `u = G/L`, and `P(u) = Σ_{K=2}^{5} c_K u^K` with
`c₂, c₃, c₄ ≤ 0 < c₅`. Let `D` be the polygon `Re(e(−k/64)u) ≤ h_k`, `k = 0, …, 63`, with
certified supports `h_k` (`h_{64−k} = h_k`). The criterion combines:

* on the minor arcs off `{u ∉ D}`, the certificate `|P(u)| ≤ q|u|²`, so that part is priced by
  the `|u|²` price `C̄₂′ = ½(C̄₁ − 2)R₀C₀ + (1 − p)(log 2)/2`;
* on the minor arcs inside `{u ∉ D}`, an exceptional-set estimate (the prime sum has mean square
  `o(N)` there);
* on the major arcs, Cauchy–Schwarz term by term, with the major-arc mean-square constants
  `𝒢₁₁ = C₀R₀ − 1 + (log 2)/2` and `𝒢_ll = C₀R_ll − 1` (`l = 2, 3, 4`), and
  `γ_K = √(𝒢_ll 𝒢_l′l′)` for a split `K = l + l′`.

The value is `V = (q C̄₂′ + Σ_K |c_K| γ_K) / P(1)`. If `P(1) > 0` and `V < 1`, the weighted sum
`Σ_K c_K L^{5−K} r″_K(N)` is positive for all large even `N`; since `c_K ≤ 0` for `K < 5`, the
representation count with exactly five powers of `2` is positive. -/

/-! ### 10.1 `log 2` to binary64 precision -/

/-- The binary64 number just above `log 2`. -/
def ln2Hi5 : ℚ := 390207173010335 / 2 ^ 49

/-- `log 2 ≤ 390207173010335/2⁴⁹`, from fifty-six terms of the series `−log(1 − x) = Σ xⁿ/n`
at `x = 1/2` (remainder at most `2⁻⁵⁶`). -/
theorem log_two_le_ln2Hi5 : Real.log 2 ≤ (ln2Hi5 : ℝ) := by
  have t : |(2⁻¹ : ℝ)| = 2⁻¹ := by rw [abs_of_pos]; norm_num
  have z := Real.abs_log_sub_add_sum_range_le (show |(2⁻¹ : ℝ)| < 1 by rw [t]; norm_num) 56
  rw [t] at z
  rw [show (1 : ℝ) - 2⁻¹ = 2⁻¹ by norm_num, Real.log_inv] at z
  have h := (abs_le.1 z).1
  simp only [sum_range_succ, sum_range_zero] at h
  norm_num at h
  unfold ln2Hi5
  push_cast
  linarith

theorem ln2Hi5_le : ln2Hi5 ≤ log2Up' := by norm_num [ln2Hi5, log2Up']

/-! ### 10.2 Data and the exact value -/

/-- The coefficients `c₂, c₃, c₄, c₅` of `P`. -/
def c5K : Fin 4 → ℚ :=
  ![-1888851 / 10 ^ 9, -2995411 / (5 * 10 ^ 7), -401728483 / (5 * 10 ^ 8), 1865254037 / 10 ^ 9]

/-- The constant of the certificate `|P(u)| ≤ q|u|²` on `D`. -/
def q5 : ℚ := 256096633 / 10 ^ 9

/-- `P(1) = c₂ + c₃ + c₄ + c₅`. -/
def P1five : ℚ := ∑ K, c5K K

theorem P1five_eq : P1five = 1 := by
  simp [P1five, Fin.sum_univ_four, c5K]
  norm_num

/-- The sign pattern `c₂, c₃, c₄ < 0 < c₅`. -/
theorem c5K_signs : c5K 0 < 0 ∧ c5K 1 < 0 ∧ c5K 2 < 0 ∧ 0 < c5K 3 := by
  simp [c5K]
  norm_num

theorem q5_nonneg : 0 ≤ q5 := by norm_num [q5]

/-- Upper values of the singular-series heads `Σ_{m ≤ 4000} f(m) P_m(l, l)` (`l = 2, 3, 4`; exact
rationals from exact counts, each term rounded up at `10⁻³⁰`). -/
def head5 : Fin 3 → ℚ :=
  ![1596990543552942844922971495670 / 10 ^ 30, 1533783665322220607138077281123 / 10 ^ 30,
    1519264761543055300294649691073 / 10 ^ 30]

/-- The tail `R₀^{up} − Σ_{m ≤ 4000} f(m)/ord_m(2)`; it bounds `Σ_{m > 4000} f(m) P_m(l, l)`
because `P_m(l, l) ≤ 1/ord_m(2)`. -/
def tail5 : ℚ := 7500593528200736370688488190 / 10 ^ 30

/-- Upper values of `R_ll`, `l = 2, 3, 4`. -/
def RUp5 (l : Fin 3) : ℚ := head5 l + tail5

/-- Upper values of `𝒢_ll`, `l = 1, …, 4` (index `l − 1`). -/
def GUp5 : Fin 4 → ℚ :=
  ![C0Up * R0Up - 1 + ln2Hi5 / 2, C0Up * RUp5 0 - 1, C0Up * RUp5 1 - 1, C0Up * RUp5 2 - 1]

/-- The splits `K = l + l′` (indices `l − 1`, `l′ − 1`): `2 = 1 + 1`, `3 = 1 + 2`, `4 = 2 + 2`,
`5 = 2 + 3`. -/
def splitL5 : Fin 4 → Fin 4 := ![0, 0, 1, 1]
def splitR5 : Fin 4 → Fin 4 := ![0, 1, 1, 2]

/-- Upper values of `γ_K`, `K = 2, …, 5`: the square roots rounded up at `10⁻¹²`. -/
def gamUp5 : Fin 4 → ℚ :=
  ![625524221885 / 10 ^ 12, 192473143742 / 10 ^ 12, 59223783454 / 10 ^ 12, 32190673827 / 10 ^ 12]

theorem GUp5_pos (l : Fin 4) : 0 < GUp5 l := by
  fin_cases l <;> simp [GUp5, RUp5, head5, tail5, C0Up, R0Up, ln2Hi5] <;> norm_num

theorem gamUp5_nonneg (K : Fin 4) : 0 ≤ gamUp5 K := by
  fin_cases K <;> simp [gamUp5] <;> norm_num

/-- `γ_K ≤ gamUp5 K`: the square of the rounded value dominates the product. -/
theorem gamUp5_sq (K : Fin 4) : GUp5 (splitL5 K) * GUp5 (splitR5 K) ≤ gamUp5 K ^ 2 := by
  fin_cases K <;>
    simp [GUp5, RUp5, head5, tail5, C0Up, R0Up, ln2Hi5, gamUp5, splitL5, splitR5] <;> norm_num

/-- Each `gamUp5 K` is the square root rounded up at the twelfth decimal. -/
theorem gamUp5_tight (K : Fin 4) :
    (gamUp5 K - 1 / 10 ^ 12) ^ 2 < GUp5 (splitL5 K) * GUp5 (splitR5 K) := by
  fin_cases K <;>
    simp [GUp5, RUp5, head5, tail5, C0Up, R0Up, ln2Hi5, gamUp5, splitL5, splitR5] <;> norm_num

/-- The criterion value at `C̄₁ = B` with the upper constants. -/
def V5 (B : ℚ) : ℚ := (q5 * c2E B pLoE ln2Hi5 + ∑ K, |c5K K| * gamUp5 K) / P1five

/-- **The exact value at `C̄₁ = 6.749476`.** -/
theorem V5_eq : V5 cbarE =
    5859797061898558395923215226968982472760651 / 6184752906240000000000000000000000000000000 := by
  rw [V5, P1five_eq]
  simp [Fin.sum_univ_four, c5K, gamUp5, c2E, cbarE, pLoE, ln2Hi5, q5, R0Up, C0Up]
  norm_num

/-- **`V ≤ 0.947458557 < 1` at `C̄₁ = 6.749476`.** -/
theorem V5_le : V5 cbarE ≤ 947458557 / 10 ^ 9 := by
  rw [V5_eq]; norm_num

/-- The margin `1 − V ≥ 0.052541443`. -/
theorem V5_margin : 52541443 / 10 ^ 9 ≤ 1 - V5 cbarE := by
  rw [V5_eq]; norm_num

theorem V5_lt_one_cert : V5 cbarE < 1 :=
  lt_of_le_of_lt V5_le (by norm_num)

/-- `V` is affine in `C̄₁` with slope `q R₀C₀ / (2P(1))`. -/
theorem V5_sub (B B' : ℚ) : V5 B' - V5 B = (B' - B) * (q5 * R0Up * C0Up / 2) := by
  simp only [V5, P1five_eq, div_one, c2E]
  ring

/-- `V` is increasing in `C̄₁`. -/
theorem V5_mono {B B' : ℚ} (h : B ≤ B') : V5 B ≤ V5 B' := by
  have hs := V5_sub B B'
  have hp : 0 ≤ q5 * R0Up * C0Up / 2 := by norm_num [q5, R0Up, C0Up]
  have := mul_nonneg (sub_nonneg.2 h) hp
  linarith

/-- `V < 1` at `C̄₁ = 7.070305`. -/
theorem V5_at_max : V5 (7070305 / 10 ^ 6) < 1 := by
  rw [V5, P1five_eq]
  simp [Fin.sum_univ_four, c5K, gamUp5, c2E, pLoE, ln2Hi5, q5, R0Up, C0Up]
  norm_num

/-- `V > 1` at `C̄₁ = 7.070306`. -/
theorem V5_above : 1 < V5 (7070306 / 10 ^ 6) := by
  rw [V5, P1five_eq]
  simp [Fin.sum_univ_four, c5K, gamUp5, c2E, pLoE, ln2Hi5, q5, R0Up, C0Up]
  norm_num

/-- **`V < 1` for every `C̄₁ ≤ 7.070305`.** -/
theorem V5_lt_one {B : ℚ} (h : B ≤ 7070305 / 10 ^ 6) : V5 B < 1 :=
  lt_of_le_of_lt (V5_mono h) V5_at_max

/-- The other two values: at `C̄₁ = 6.645022`, `V ≤ 0.930352389`; at `6.7814 + 10⁻⁶`,
`V ≤ 0.952686834`. -/
theorem V5_refined : V5 (6645022 / 10 ^ 6) ≤ 930352389 / 10 ^ 9 := by
  rw [V5, P1five_eq]
  simp [Fin.sum_univ_four, c5K, gamUp5, c2E, pLoE, ln2Hi5, q5, R0Up, C0Up]
  norm_num

theorem V5_uniform : V5 (67814 / 10 ^ 4 + 1 / 10 ^ 6) ≤ 952686834 / 10 ^ 9 := by
  rw [V5, P1five_eq]
  simp [Fin.sum_univ_four, c5K, gamUp5, c2E, pLoE, ln2Hi5, q5, R0Up, C0Up]
  norm_num

/-! ### 10.3 The real constants -/

/-- `𝒢_ll`, `l = 1, …, 4` (index `l − 1`), as functions of `C₀`, `R₀` and `R_ll`. -/
noncomputable def gram5 (C0 R0 : ℝ) (R : Fin 3 → ℝ) : Fin 4 → ℝ :=
  ![C0 * R0 - 1 + Real.log 2 / 2, C0 * R 0 - 1, C0 * R 1 - 1, C0 * R 2 - 1]

/-- The criterion value for the real constants, with the major-arc mean squares `m`. -/
noncomputable def value5 (Cbar R0 C0 p : ℝ) (m : Fin 4 → ℝ) : ℝ :=
  ((q5 : ℝ) * c2bar Cbar R0 C0 (1 - p) +
    ∑ K, |(c5K K : ℝ)| * (Real.sqrt (m (splitL5 K)) * Real.sqrt (m (splitR5 K)))) / (P1five : ℝ)

/-- The constants of the criterion, with the ranges used. -/
structure K5Constants where
  R0 : ℝ
  C0 : ℝ
  /-- `log P / log N` for the major-arc parameter `P`. -/
  p : ℝ
  /-- `R_ll = Σ_m f(m) P_m(l, l)`, `l = 2, 3, 4`. -/
  R : Fin 3 → ℝ
  R0_nonneg : 0 ≤ R0
  R0_le : R0 ≤ (R0Up : ℝ)
  C0_nonneg : 0 ≤ C0
  C0_le : C0 ≤ (C0Up : ℝ)
  p_ge : (pLoE : ℝ) ≤ p
  /-- The exact heads plus the tail bound. -/
  R_le : ∀ l, R l ≤ (RUp5 l : ℝ)

namespace K5Constants

variable (K : K5Constants)

theorem gram_le (l : Fin 4) : gram5 K.C0 K.R0 K.R l ≤ (GUp5 l : ℝ) := by
  have hC0 : (0 : ℝ) ≤ (C0Up : ℝ) := by norm_num [C0Up]
  have hR : ∀ j, K.R j * K.C0 ≤ (RUp5 j : ℝ) * (C0Up : ℝ) := fun j => by
    have h0 : (0 : ℝ) ≤ (RUp5 j : ℝ) := by
      have : (0 : ℚ) ≤ RUp5 j := by
        fin_cases j <;> simp [RUp5, head5, tail5] <;> norm_num
      exact_mod_cast this
    exact mul_le_mul_of_le_of_le' (K.R_le j) h0 K.C0_nonneg K.C0_le
  have hR0 : K.R0 * K.C0 ≤ (R0Up : ℝ) * (C0Up : ℝ) :=
    mul_le_mul K.R0_le K.C0_le K.C0_nonneg (by norm_num [R0Up])
  have hl := log_two_le_ln2Hi5
  fin_cases l
  · simp [gram5, GUp5]; nlinarith
  · simp [gram5, GUp5]; nlinarith [hR 0]
  · simp [gram5, GUp5]; nlinarith [hR 1]
  · simp [gram5, GUp5]; nlinarith [hR 2]

/-- `C̄₂′` is monotone in `C̄₁`, `R₀`, `C₀`, `1 − p` and `log 2`. -/
theorem c2bar_le {Cbar : ℝ} {B : ℚ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ)) :
    c2bar Cbar K.R0 K.C0 (1 - K.p) ≤ (c2E B pLoE ln2Hi5 : ℝ) := by
  have hB' : (2 : ℝ) ≤ (B : ℝ) := by exact_mod_cast hB
  have hp1 : (pLoE : ℝ) ≤ 1 := by norm_num [pLoE]
  have hp := K.p_ge
  have hRC : K.R0 * K.C0 ≤ (R0Up : ℝ) * (C0Up : ℝ) :=
    mul_le_mul K.R0_le K.C0_le K.C0_nonneg (by norm_num [R0Up])
  have h1 : (Cbar - 2) * (K.R0 * K.C0) ≤ ((B : ℝ) - 2) * ((R0Up : ℝ) * (C0Up : ℝ)) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (mul_nonneg K.R0_nonneg K.C0_nonneg) hRC
  have h2 : (1 - K.p) * Real.log 2 ≤ (1 - (pLoE : ℝ)) * (ln2Hi5 : ℝ) :=
    mul_le_mul_of_le_of_le' (by linarith) (by linarith)
      (Real.log_nonneg (by norm_num)) log_two_le_ln2Hi5
  unfold c2bar c2E
  push_cast
  nlinarith [h1, h2]

/-- Cauchy–Schwarz on the major arcs: mean squares below `𝒢` give the product below
`gamUp5 K`. -/
theorem cs_le {m : Fin 4 → ℝ} (h0 : ∀ l, 0 ≤ m l) (hm : ∀ l, m l ≤ gram5 K.C0 K.R0 K.R l)
    (Kd : Fin 4) :
    Real.sqrt (m (splitL5 Kd)) * Real.sqrt (m (splitR5 Kd)) ≤ (gamUp5 Kd : ℝ) := by
  have ha := (hm (splitL5 Kd)).trans (K.gram_le _)
  have hb := (hm (splitR5 Kd)).trans (K.gram_le _)
  have hGa : (0 : ℝ) ≤ (GUp5 (splitL5 Kd) : ℝ) := by exact_mod_cast (GUp5_pos _).le
  have hprod : m (splitL5 Kd) * m (splitR5 Kd) ≤
      (GUp5 (splitL5 Kd) : ℝ) * (GUp5 (splitR5 Kd) : ℝ) :=
    mul_le_mul ha hb (h0 _) hGa
  have hsq : (GUp5 (splitL5 Kd) : ℝ) * (GUp5 (splitR5 Kd) : ℝ) ≤ (gamUp5 Kd : ℝ) ^ 2 := by
    exact_mod_cast gamUp5_sq Kd
  have hg : (0 : ℝ) ≤ (gamUp5 Kd : ℝ) := by exact_mod_cast gamUp5_nonneg Kd
  rw [← Real.sqrt_mul (h0 _)]
  calc Real.sqrt (m (splitL5 Kd) * m (splitR5 Kd)) ≤ Real.sqrt ((gamUp5 Kd : ℝ) ^ 2) :=
        Real.sqrt_le_sqrt (hprod.trans hsq)
    _ = (gamUp5 Kd : ℝ) := Real.sqrt_sq hg

/-- The value with the real constants is at most `V5 B` whenever `C̄₁ ≤ B`. -/
theorem value_le {Cbar : ℝ} {B : ℚ} {m : Fin 4 → ℝ} (hB : 2 ≤ B) (hC : Cbar ≤ (B : ℝ))
    (h0 : ∀ l, 0 ≤ m l) (hm : ∀ l, m l ≤ gram5 K.C0 K.R0 K.R l) :
    value5 Cbar K.R0 K.C0 K.p m ≤ (V5 B : ℝ) := by
  have h1 := K.c2bar_le hB hC
  have hq : (0 : ℝ) ≤ (q5 : ℝ) := by exact_mod_cast q5_nonneg
  have h2 : ∑ Kd, |(c5K Kd : ℝ)| * (Real.sqrt (m (splitL5 Kd)) * Real.sqrt (m (splitR5 Kd))) ≤
      ∑ Kd, |(c5K Kd : ℝ)| * (gamUp5 Kd : ℝ) :=
    Finset.sum_le_sum fun Kd _ => mul_le_mul_of_nonneg_left (K.cs_le h0 hm Kd) (abs_nonneg _)
  have hP : (P1five : ℝ) = 1 := by exact_mod_cast P1five_eq
  unfold value5 V5
  rw [hP, P1five_eq]
  push_cast
  rw [div_one, div_one]
  nlinarith [mul_le_mul_of_nonneg_left h1 hq]

/-- **The criterion `V < 1` for every `C̄₁ ≤ 7.070305`**, monotonically in every constant. -/
theorem value_lt_one {Cbar : ℝ} {m : Fin 4 → ℝ} (hC : Cbar ≤ 7070305 / 10 ^ 6)
    (h0 : ∀ l, 0 ≤ m l) (hm : ∀ l, m l ≤ gram5 K.C0 K.R0 K.R l) :
    value5 Cbar K.R0 K.C0 K.p m < 1 := by
  have hC' : Cbar ≤ ((7070305 / 10 ^ 6 : ℚ) : ℝ) := by push_cast; linarith
  have h := K.value_le (Cbar := Cbar) (B := 7070305 / 10 ^ 6) (by norm_num) hC' h0 hm
  have h1 : ((V5 (7070305 / 10 ^ 6) : ℚ) : ℝ) < 1 := by exact_mod_cast V5_at_max
  linarith

/-- At `C̄₁ ≤ 6.749476`: `V ≤ 0.947458557`. -/
theorem value_le_cert {Cbar : ℝ} {m : Fin 4 → ℝ} (hC : Cbar ≤ (cbarE : ℝ))
    (h0 : ∀ l, 0 ≤ m l) (hm : ∀ l, m l ≤ gram5 K.C0 K.R0 K.R l) :
    value5 Cbar K.R0 K.C0 K.p m ≤ 947458557 / 10 ^ 9 := by
  have h := K.value_le (by norm_num [cbarE]) hC h0 hm
  have h1 : ((V5 cbarE : ℚ) : ℝ) ≤ ((947458557 / 10 ^ 9 : ℚ) : ℝ) := by exact_mod_cast V5_le
  push_cast at h1
  linarith

end K5Constants

/-! ### 10.4 The polygon and the certificate -/

/-- The certified supports `h_k`, `k = 0, …, 32`, multiples of `10⁻⁷`. -/
def hS5 : Fin 33 → ℚ :=
  ![7318217 / 10 ^ 7, 7297494 / 10 ^ 7, 7237340 / 10 ^ 7, 7140338 / 10 ^ 7, 7004299 / 10 ^ 7,
    6830820 / 10 ^ 7, 6624415 / 10 ^ 7, 6386589 / 10 ^ 7, 6123122 / 10 ^ 7, 5840842 / 10 ^ 7,
    5556558 / 10 ^ 7, 5300746 / 10 ^ 7, 5090718 / 10 ^ 7, 4919471 / 10 ^ 7, 4777700 / 10 ^ 7,
    4658883 / 10 ^ 7, 4558566 / 10 ^ 7, 4473630 / 10 ^ 7, 4401432 / 10 ^ 7, 4339788 / 10 ^ 7,
    4286961 / 10 ^ 7, 4241676 / 10 ^ 7, 4203440 / 10 ^ 7, 4172726 / 10 ^ 7, 4150726 / 10 ^ 7,
    4138940 / 10 ^ 7, 4137729 / 10 ^ 7, 4145324 / 10 ^ 7, 4157717 / 10 ^ 7, 4171097 / 10 ^ 7,
    4182591 / 10 ^ 7, 4190185 / 10 ^ 7, 4192855 / 10 ^ 7]

/-- The support in direction `k/64`: `h_{min(k, 64 − k)}`. -/
def h64 (k : Fin 64) : ℚ := hS5 ⟨min (k : ℕ) (64 - (k : ℕ)), by omega⟩

/-- `u ∈ D`: `Re(e(−k/64)u) ≤ h_k` for `k = 0, …, 63`. -/
def inD5 (u : ℂ) : Prop :=
  ∀ k : Fin 64, Real.cos (2 * Real.pi * (k : ℕ) / 64) * u.re +
    Real.sin (2 * Real.pi * (k : ℕ) / 64) * u.im ≤ (h64 k : ℝ)

/-- `P(u) = Σ_K c_K u^K`. -/
noncomputable def P5 (u : ℂ) : ℂ := ∑ K : Fin 4, (c5K K : ℂ) * u ^ ((K : ℕ) + 2)

/-- The certificate: `|P(u)| ≤ q|u|²` on `D ∩ {|u| ≤ 1}` (`|G| ≤ L`, so `|u| ≤ 1` always). -/
def K5Certificate : Prop := ∀ u : ℂ, ‖u‖ ≤ 1 → inD5 u → ‖P5 u‖ ≤ (q5 : ℝ) * ‖u‖ ^ 2

/-! ### 10.5 The certificate holds

The proof has four parts.

1. A rational outer polygon `D″ = {c_k Re u + s_k Im u ≤ h′_k}` with rational normals
   `(c_k, s_k)` and enlarged supports `h′_k` contains `D ∩ {|u| ≤ 1}`. The normals are compared
   with `e(k/64) = ω^k`, `ω = e(1/64)`, through the exact powers of a rational `w` with
   `|ω − w| ≤ 10⁻²⁸`; `cos(π/32)` and `sin(π/32)` are bracketed by nested square roots.
2. Every frontier point of `D″` lies on one of its 64 edges `[V_k, V_{k+1}]`, where `V_k` is the
   intersection of the lines `k − 1` and `k`.
3. On each edge, `q² − |p(V_k + t(V_{k+1} − V_k))|²` (`p = P/u²`) is a polynomial of degree 6 in
   `t` with nonnegative Bernstein coefficients, so `|p| ≤ q` on the edge.
4. By the maximum modulus principle `|p| ≤ q` on `D″`, so `|P(u)| ≤ q|u|²` on `D ∩ {|u| ≤ 1}`.

All finite checks are exact rational computations, evaluated by the kernel (`decide +kernel`). -/

/-- Numerators over `10¹⁵` of the rational normals' first coordinates `c_k ≈ cos(2πk/64)`. -/
def cN5 : Fin 64 → ℤ :=
  ![1000000000000000, 995184726672197, 980785280403230, 956940335732209, 923879532511287,
    881921264348355, 831469612302545, 773010453362737, 707106781186548, 634393284163645,
    555570233019602, 471396736825998, 382683432365090, 290284677254462, 195090322016128,
    98017140329561, 0, -98017140329561, -195090322016128, -290284677254462, -382683432365090,
    -471396736825998, -555570233019602, -634393284163645, -707106781186548, -773010453362737,
    -831469612302545, -881921264348355, -923879532511287, -956940335732209, -980785280403230,
    -995184726672197, -1000000000000000, -995184726672197, -980785280403230, -956940335732209,
    -923879532511287, -881921264348355, -831469612302545, -773010453362737, -707106781186548,
    -634393284163645, -555570233019602, -471396736825998, -382683432365090, -290284677254462,
    -195090322016128, -98017140329561, 0, 98017140329561, 195090322016128, 290284677254462,
    382683432365090, 471396736825998, 555570233019602, 634393284163645, 707106781186548,
    773010453362737, 831469612302545, 881921264348355, 923879532511287, 956940335732209,
    980785280403230, 995184726672197]

/-- Numerators over `10¹⁵` of the second coordinates `s_k ≈ sin(2πk/64)`. -/
def sN5 : Fin 64 → ℤ :=
  ![0, 98017140329561, 195090322016128, 290284677254462, 382683432365090, 471396736825998,
    555570233019602, 634393284163645, 707106781186548, 773010453362737, 831469612302545,
    881921264348355, 923879532511287, 956940335732209, 980785280403230, 995184726672197,
    1000000000000000, 995184726672197, 980785280403230, 956940335732209, 923879532511287,
    881921264348355, 831469612302545, 773010453362737, 707106781186548, 634393284163645,
    555570233019602, 471396736825998, 382683432365090, 290284677254462, 195090322016128,
    98017140329561, 0, -98017140329561, -195090322016128, -290284677254462, -382683432365090,
    -471396736825998, -555570233019602, -634393284163645, -707106781186548, -773010453362737,
    -831469612302545, -881921264348355, -923879532511287, -956940335732209, -980785280403230,
    -995184726672197, -1000000000000000, -995184726672197, -980785280403230, -956940335732209,
    -923879532511287, -881921264348355, -831469612302545, -773010453362737, -707106781186548,
    -634393284163645, -555570233019602, -471396736825998, -382683432365090, -290284677254462,
    -195090322016128, -98017140329561]

/-- Numerators over `10¹⁵` of the enlarged supports `h′_k ≥ h_k`. -/
def hpN5 : Fin 64 → ℤ :=
  ![731821700000000, 729749400000001, 723734000000001, 714033800000001, 700429900000001,
    683082000000001, 662441500000001, 638658900000001, 612312200000001, 584084200000001,
    555655800000001, 530074600000001, 509071800000001, 491947100000001, 477770000000001,
    465888300000001, 455856600000001, 447363000000001, 440143200000001, 433978800000001,
    428696100000001, 424167600000001, 420344000000001, 417272600000001, 415072600000001,
    413894000000001, 413772900000001, 414532400000001, 415771700000001, 417109700000001,
    418259100000001, 419018500000001, 419285500000001, 419018500000001, 418259100000001,
    417109700000001, 415771700000001, 414532400000001, 413772900000001, 413894000000001,
    415072600000001, 417272600000001, 420344000000001, 424167600000001, 428696100000001,
    433978800000001, 440143200000001, 447363000000001, 455856600000001, 465888300000001,
    477770000000001, 491947100000001, 509071800000001, 530074600000001, 555655800000001,
    584084200000001, 612312200000001, 638658900000001, 662441500000001, 683082000000001,
    700429900000001, 714033800000001, 723734000000001, 729749400000001]

def sqL1 : ℚ := 1414213562373095048801688724209 / 1000000000000000000000000000000
def sqU1 : ℚ := 141421356237309504880168872421 / 100000000000000000000000000000

def sqL2 : ℚ := 1847759065022573512256366378793 / 1000000000000000000000000000000
def sqU2 : ℚ := 923879532511286756128183189397 / 500000000000000000000000000000

def sqL3 : ℚ := 490392640201615224563091118067 / 250000000000000000000000000000
def sqU3 : ℚ := 1961570560806460898252364472269 / 1000000000000000000000000000000

def sqL4 : ℚ := 995184726672196886244836953109 / 500000000000000000000000000000
def sqU4 : ℚ := 99518472667219688624483695311 / 50000000000000000000000000000

def sqLs : ℚ := 7841371226364848159535645111 / 40000000000000000000000000000
def sqUs : ℚ := 196034280659121203988391127779 / 1000000000000000000000000000000

/-- The rational outer polygon's data as rationals. -/
def cR5 (k : Fin 64) : ℚ := (cN5 k : ℚ) / 10 ^ 15
def sR5 (k : Fin 64) : ℚ := (sN5 k : ℚ) / 10 ^ 15
def hpR5 (k : Fin 64) : ℚ := (hpN5 k : ℚ) / 10 ^ 15

/-- `D″ = {u : c_k Re u + s_k Im u ≤ h′_k, k = 0, …, 63}`. -/
def Dout5 : Set ℂ :=
  {u | ∀ k : Fin 64, (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im ≤ (hpR5 k : ℝ)}

/-! #### Gaussian rationals -/

/-- Products, sums and real multiples of pairs `(x, y) ↔ x + yi`, and the map to `ℂ`. -/
def qmul (x y : ℚ × ℚ) : ℚ × ℚ := (x.1 * y.1 - x.2 * y.2, x.1 * y.2 + x.2 * y.1)
def qadd (x y : ℚ × ℚ) : ℚ × ℚ := (x.1 + y.1, x.2 + y.2)
def qsmul (r : ℚ) (x : ℚ × ℚ) : ℚ × ℚ := (r * x.1, r * x.2)
def qtoC (x : ℚ × ℚ) : ℂ := ⟨(x.1 : ℝ), (x.2 : ℝ)⟩

theorem qtoC_re (x : ℚ × ℚ) : (qtoC x).re = (x.1 : ℝ) := rfl
theorem qtoC_im (x : ℚ × ℚ) : (qtoC x).im = (x.2 : ℝ) := rfl

theorem qtoC_qmul (x y : ℚ × ℚ) : qtoC (qmul x y) = qtoC x * qtoC y := by
  apply Complex.ext <;> simp [qtoC, qmul, Complex.mul_re, Complex.mul_im]

theorem qtoC_qadd (x y : ℚ × ℚ) : qtoC (qadd x y) = qtoC x + qtoC y := by
  apply Complex.ext <;> simp [qtoC, qadd]

theorem qtoC_qsmul (r : ℚ) (x : ℚ × ℚ) : qtoC (qsmul r x) = (r : ℂ) * qtoC x := by
  apply Complex.ext <;> simp [qtoC, qsmul]

theorem qtoC_real (r : ℚ) : qtoC (r, 0) = (r : ℂ) := by
  apply Complex.ext <;> simp [qtoC]

/-! #### Part 1: `D ∩ {|u| ≤ 1} ⊆ D″` -/

theorem sqrt_between {x lo hi : ℝ} (hlo : 0 ≤ lo) (h1 : lo ^ 2 ≤ x) (h2 : x ≤ hi ^ 2)
    (hhi : 0 ≤ hi) : lo ≤ Real.sqrt x ∧ Real.sqrt x ≤ hi := by
  constructor
  · calc lo = Real.sqrt (lo ^ 2) := (Real.sqrt_sq hlo).symm
      _ ≤ Real.sqrt x := Real.sqrt_le_sqrt h1
  · calc Real.sqrt x ≤ Real.sqrt (hi ^ 2) := Real.sqrt_le_sqrt h2
      _ = hi := Real.sqrt_sq hhi

/-- `cos(π/32) = √(2 + √(2 + √(2 + √2)))/2 ∈ [sqL4/2, sqU4/2]` and
`sin(π/32) = √(2 − √(2 + √(2 + √2)))/2 ∈ [sqLs/2, sqUs/2]`. -/
theorem cos_sin_pi_div_32_bounds :
    ((sqL4 / 2 : ℚ) : ℝ) ≤ Real.cos (Real.pi / 32) ∧
      Real.cos (Real.pi / 32) ≤ ((sqU4 / 2 : ℚ) : ℝ) ∧
      ((sqLs / 2 : ℚ) : ℝ) ≤ Real.sin (Real.pi / 32) ∧
      Real.sin (Real.pi / 32) ≤ ((sqUs / 2 : ℚ) : ℝ) := by
  have b1 := sqrt_between (x := 2) (lo := (sqL1 : ℝ)) (hi := (sqU1 : ℝ))
    (by norm_num [sqL1]) (by norm_num [sqL1]) (by norm_num [sqU1]) (by norm_num [sqU1])
  have b2 := sqrt_between (x := 2 + Real.sqrt 2) (lo := (sqL2 : ℝ)) (hi := (sqU2 : ℝ))
    (by norm_num [sqL2])
    (by have : ((sqL2 : ℚ) : ℝ) ^ 2 ≤ 2 + (sqL1 : ℝ) := by norm_num [sqL1, sqL2]
        linarith [b1.1])
    (by have : 2 + ((sqU1 : ℚ) : ℝ) ≤ (sqU2 : ℝ) ^ 2 := by norm_num [sqU1, sqU2]
        linarith [b1.2])
    (by norm_num [sqU2])
  have b3 := sqrt_between (x := 2 + Real.sqrt (2 + Real.sqrt 2)) (lo := (sqL3 : ℝ))
    (hi := (sqU3 : ℝ)) (by norm_num [sqL3])
    (by have : ((sqL3 : ℚ) : ℝ) ^ 2 ≤ 2 + (sqL2 : ℝ) := by norm_num [sqL2, sqL3]
        linarith [b2.1])
    (by have : 2 + ((sqU2 : ℚ) : ℝ) ≤ (sqU3 : ℝ) ^ 2 := by norm_num [sqU2, sqU3]
        linarith [b2.2])
    (by norm_num [sqU3])
  have b4 := sqrt_between (x := 2 + Real.sqrt (2 + Real.sqrt (2 + Real.sqrt 2)))
    (lo := (sqL4 : ℝ)) (hi := (sqU4 : ℝ)) (by norm_num [sqL4])
    (by have : ((sqL4 : ℚ) : ℝ) ^ 2 ≤ 2 + (sqL3 : ℝ) := by norm_num [sqL3, sqL4]
        linarith [b3.1])
    (by have : 2 + ((sqU3 : ℚ) : ℝ) ≤ (sqU4 : ℝ) ^ 2 := by norm_num [sqU3, sqU4]
        linarith [b3.2])
    (by norm_num [sqU4])
  have bs := sqrt_between (x := 2 - Real.sqrt (2 + Real.sqrt (2 + Real.sqrt 2)))
    (lo := (sqLs : ℝ)) (hi := (sqUs : ℝ)) (by norm_num [sqLs])
    (by have : ((sqLs : ℚ) : ℝ) ^ 2 ≤ 2 - (sqU3 : ℝ) := by norm_num [sqU3, sqLs]
        linarith [b3.2])
    (by have : 2 - ((sqL3 : ℚ) : ℝ) ≤ (sqUs : ℝ) ^ 2 := by norm_num [sqL3, sqUs]
        linarith [b3.1])
    (by norm_num [sqUs])
  rw [Real.cos_pi_div_thirty_two, Real.sin_pi_div_thirty_two]
  push_cast
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith [b4.1, b4.2, bs.1, bs.2]

/-- The rational approximation `w` of `ω = e(1/64)`, and its exact powers. -/
def wQ5 : ℚ × ℚ := (sqL4 / 2, sqLs / 2)

def wpow5 : ℕ → ℚ × ℚ
  | 0 => (1, 0)
  | n + 1 => qmul (wpow5 n) wQ5

/-- The error allowed per power. -/
def dW5 : ℚ := 1 / 10 ^ 28

theorem wQ5_normSq : wQ5.1 ^ 2 + wQ5.2 ^ 2 ≤ 1 := by
  norm_num [wQ5, sqL4, sqLs]

/-- `ω = e(1/64)`. -/
noncomputable def om5 : ℂ := Complex.exp (((Real.pi / 32 : ℝ) : ℂ) * Complex.I)

theorem om5_pow (k : ℕ) :
    om5 ^ k = Real.cos (2 * Real.pi * k / 64) + Real.sin (2 * Real.pi * k / 64) * Complex.I := by
  rw [om5, ← Complex.exp_nat_mul, ← mul_assoc, show ((k : ℂ) * ((Real.pi / 32 : ℝ) : ℂ)) =
    ((2 * Real.pi * k / 64 : ℝ) : ℂ) by push_cast; ring, Complex.exp_ofReal_mul_I]

theorem norm_om5 : ‖om5‖ = 1 := Complex.norm_exp_ofReal_mul_I _

theorem norm_wQ5 : ‖qtoC wQ5‖ ≤ 1 := by
  have h : ‖qtoC wQ5‖ ^ 2 ≤ 1 := by
    rw [Complex.sq_norm, Complex.normSq_apply, qtoC_re, qtoC_im]
    have := wQ5_normSq
    have h' : ((wQ5.1 ^ 2 + wQ5.2 ^ 2 : ℚ) : ℝ) ≤ 1 := by exact_mod_cast this
    push_cast at h'
    nlinarith
  nlinarith [norm_nonneg (qtoC wQ5)]

theorem om5_sub_w : ‖om5 - qtoC wQ5‖ ≤ (dW5 : ℝ) := by
  obtain ⟨c1, c2, s1, s2⟩ := cos_sin_pi_div_32_bounds
  have hre : (om5 - qtoC wQ5).re = Real.cos (Real.pi / 32) - ((sqL4 / 2 : ℚ) : ℝ) := by
    rw [Complex.sub_re, om5, Complex.exp_ofReal_mul_I_re, qtoC_re]; rfl
  have him : (om5 - qtoC wQ5).im = Real.sin (Real.pi / 32) - ((sqLs / 2 : ℚ) : ℝ) := by
    rw [Complex.sub_im, om5, Complex.exp_ofReal_mul_I_im, qtoC_im]; rfl
  have hd : ((sqU4 / 2 : ℚ) : ℝ) - ((sqL4 / 2 : ℚ) : ℝ) + (((sqUs / 2 : ℚ) : ℝ) -
      ((sqLs / 2 : ℚ) : ℝ)) ≤ (dW5 : ℝ) := by
    norm_num [sqU4, sqL4, sqUs, sqLs, dW5]
  calc ‖om5 - qtoC wQ5‖ ≤ |(om5 - qtoC wQ5).re| + |(om5 - qtoC wQ5).im| :=
        Complex.norm_le_abs_re_add_abs_im _
    _ ≤ (dW5 : ℝ) := by
        rw [hre, him, abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
        linarith

theorem qtoC_wpow5 (k : ℕ) : qtoC (wpow5 k) = qtoC wQ5 ^ k := by
  induction k with
  | zero => apply Complex.ext <;> simp [wpow5, qtoC]
  | succ n ih => rw [wpow5, qtoC_qmul, ih, pow_succ]

theorem om5_pow_sub (k : ℕ) : ‖om5 ^ k - qtoC (wpow5 k)‖ ≤ k * (dW5 : ℝ) := by
  induction k with
  | zero =>
    rw [show qtoC (wpow5 0) = 1 from by apply Complex.ext <;> simp [wpow5, qtoC]]
    simp
  | succ n ih =>
    rw [qtoC_wpow5] at ih ⊢
    have e : om5 ^ (n + 1) - qtoC wQ5 ^ (n + 1) =
        om5 ^ n * (om5 - qtoC wQ5) + (om5 ^ n - qtoC wQ5 ^ n) * qtoC wQ5 := by ring
    rw [e]
    have h1 : ‖om5 ^ n * (om5 - qtoC wQ5)‖ ≤ (dW5 : ℝ) := by
      rw [norm_mul, norm_pow, norm_om5, one_pow, one_mul]; exact om5_sub_w
    have h2 : ‖(om5 ^ n - qtoC wQ5 ^ n) * qtoC wQ5‖ ≤ n * (dW5 : ℝ) := by
      rw [norm_mul]
      calc ‖om5 ^ n - qtoC wQ5 ^ n‖ * ‖qtoC wQ5‖ ≤ ‖om5 ^ n - qtoC wQ5 ^ n‖ * 1 :=
            mul_le_mul_of_nonneg_left norm_wQ5 (norm_nonneg _)
        _ ≤ n * (dW5 : ℝ) := by rw [mul_one]; exact ih
    calc _ ≤ ‖om5 ^ n * (om5 - qtoC wQ5)‖ + ‖(om5 ^ n - qtoC wQ5 ^ n) * qtoC wQ5‖ :=
          norm_add_le _ _
      _ ≤ (dW5 : ℝ) + n * (dW5 : ℝ) := add_le_add h1 h2
      _ = ((n + 1 : ℕ) : ℝ) * (dW5 : ℝ) := by push_cast; ring

/-- The direction checks: the rational normal `(c_k, s_k)` is within `h′_k − h_k − k·10⁻²⁸` of
`w^k`. -/
theorem trig_checks : ∀ k : Fin 64, 0 ≤ hpR5 k - h64 k - (k : ℕ) * dW5 ∧
    (cR5 k - (wpow5 k).1) ^ 2 + (sR5 k - (wpow5 k).2) ^ 2 ≤
      (hpR5 k - h64 k - (k : ℕ) * dW5) ^ 2 := by
  decide +kernel

/-- **`D ∩ {|u| ≤ 1} ⊆ D″`.** -/
theorem mem_Dout5 {u : ℂ} (hu : ‖u‖ ≤ 1) (hD : inD5 u) : u ∈ Dout5 := by
  intro k
  obtain ⟨hm0, hm⟩ := trig_checks k
  set m : ℚ := hpR5 k - h64 k - (k : ℕ) * dW5 with hmdef
  have hm0' : (0 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm0
  -- the rational normal minus `w^k`
  set z1 : ℂ := qtoC (cR5 k, sR5 k) - qtoC (wpow5 k)
  have hz1 : ‖z1‖ ≤ (m : ℝ) := by
    have hsq : ‖z1‖ ^ 2 ≤ (m : ℝ) ^ 2 := by
      rw [Complex.sq_norm, Complex.normSq_apply]
      have h' : (((cR5 k - (wpow5 k).1) ^ 2 + (sR5 k - (wpow5 k).2) ^ 2 : ℚ) : ℝ) ≤
          ((m ^ 2 : ℚ) : ℝ) := by exact_mod_cast hm
      push_cast at h'
      simp only [z1, Complex.sub_re, Complex.sub_im, qtoC_re, qtoC_im]
      nlinarith
    nlinarith [norm_nonneg z1]
  -- `w^k` minus `ω^k`
  have hz2 : ‖qtoC (wpow5 k) - om5 ^ (k : ℕ)‖ ≤ (k : ℕ) * (dW5 : ℝ) := by
    rw [norm_sub_rev]; exact om5_pow_sub k
  set z : ℂ := qtoC (cR5 k, sR5 k) - om5 ^ (k : ℕ)
  have hz : ‖z‖ ≤ (m : ℝ) + (k : ℕ) * (dW5 : ℝ) := by
    have : z = z1 + (qtoC (wpow5 k) - om5 ^ (k : ℕ)) := by simp only [z, z1]; ring
    rw [this]
    exact (norm_add_le _ _).trans (add_le_add hz1 hz2)
  -- `Re(conj z · u) ≤ |z| |u| ≤ |z|`
  have hcs : z.re * u.re + z.im * u.im ≤ ‖z‖ := by
    have h1 : ((starRingEnd ℂ) z * u).re = z.re * u.re + z.im * u.im := by
      simp [Complex.mul_re]
    have h2 := Complex.re_le_norm ((starRingEnd ℂ) z * u)
    rw [h1, norm_mul, Complex.norm_conj] at h2
    have h3 : ‖z‖ * ‖u‖ ≤ ‖z‖ := by
      calc ‖z‖ * ‖u‖ ≤ ‖z‖ * 1 := mul_le_mul_of_nonneg_left hu (norm_nonneg _)
        _ = ‖z‖ := mul_one _
    linarith
  have hre : z.re = (cR5 k : ℝ) - Real.cos (2 * Real.pi * (k : ℕ) / 64) := by
    simp only [z, Complex.sub_re, om5_pow, qtoC_re, Complex.add_re, Complex.ofReal_re,
      Complex.mul_re, Complex.I_re, Complex.I_im, Complex.ofReal_im]
    ring
  have him : z.im = (sR5 k : ℝ) - Real.sin (2 * Real.pi * (k : ℕ) / 64) := by
    simp only [z, Complex.sub_im, om5_pow, qtoC_im, Complex.add_im, Complex.ofReal_im,
      Complex.mul_im, Complex.I_re, Complex.I_im, Complex.ofReal_re]
    ring
  have hk := hD k
  have hmR : (m : ℝ) = (hpR5 k : ℝ) - (h64 k : ℝ) - (k : ℕ) * (dW5 : ℝ) := by
    rw [hmdef]; push_cast; ring
  rw [hre, him] at hcs
  show (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im ≤ (hpR5 k : ℝ)
  nlinarith

/-! #### Part 2: the frontier of `D″` lies on the edges -/

/-- The vertex `V_k`: the intersection of the lines `k − 1` and `k`. -/
def vtx5 (k : Fin 64) : ℚ × ℚ :=
  ((hpR5 (k - 1) * sR5 k - hpR5 k * sR5 (k - 1)) / (cR5 (k - 1) * sR5 k - cR5 k * sR5 (k - 1)),
    (cR5 (k - 1) * hpR5 k - cR5 k * hpR5 (k - 1)) / (cR5 (k - 1) * sR5 k - cR5 k * sR5 (k - 1)))

/-- The edge vector `V_{k+1} − V_k`. -/
def dir5 (k : Fin 64) : ℚ × ℚ := ((vtx5 (k + 1)).1 - (vtx5 k).1, (vtx5 (k + 1)).2 - (vtx5 k).2)

/-- The geometry checks: `V_k` lies on the lines `k − 1` and `k`; the edge vector
`V_{k+1} − V_k` is nonzero; the constraints `k − 1` and `k + 1` cut the line `k` at `V_k` and
`V_{k+1}` from the correct sides. -/
theorem geom_checks : ∀ k : Fin 64,
    cR5 (k - 1) * (vtx5 k).1 + sR5 (k - 1) * (vtx5 k).2 = hpR5 (k - 1) ∧
    cR5 k * (vtx5 k).1 + sR5 k * (vtx5 k).2 = hpR5 k ∧
    cR5 k * (dir5 k).2 - sR5 k * (dir5 k).1 ≠ 0 ∧
    cR5 (k - 1) * (dir5 k).1 + sR5 (k - 1) * (dir5 k).2 < 0 ∧
    0 < cR5 (k + 1) * (dir5 k).1 + sR5 (k + 1) * (dir5 k).2 := by
  decide +kernel

/-- The axis constraints `k = 0, 16, 32, 48`. -/
theorem axis_checks : cR5 0 = 1 ∧ sR5 0 = 0 ∧ cR5 16 = 0 ∧ sR5 16 = 1 ∧ cR5 32 = -1 ∧
    sR5 32 = 0 ∧ cR5 48 = 0 ∧ sR5 48 = -1 ∧ hpR5 0 ≤ 1 ∧ hpR5 16 ≤ 1 ∧ hpR5 32 ≤ 1 ∧
    hpR5 48 ≤ 1 := by
  decide +kernel

theorem Dout5_closed : IsClosed Dout5 := by
  have : Dout5 = ⋂ k : Fin 64,
      {u : ℂ | (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im ≤ (hpR5 k : ℝ)} := by
    ext u; simp [Dout5]
  rw [this]
  exact isClosed_iInter fun k => isClosed_le (by fun_prop) continuous_const

theorem Dout5_bounded : Bornology.IsBounded Dout5 := by
  rw [Metric.isBounded_iff_subset_closedBall 0]
  refine ⟨2, fun u hu => ?_⟩
  obtain ⟨c0, s0, c16, s16, c32, s32, c48, s48, h0, h16, h32, h48⟩ := axis_checks
  have a0 := hu 0
  have a16 := hu 16
  have a32 := hu 32
  have a48 := hu 48
  rw [c0, s0] at a0
  rw [c16, s16] at a16
  rw [c32, s32] at a32
  rw [c48, s48] at a48
  have h0' : ((hpR5 0 : ℚ) : ℝ) ≤ 1 := by exact_mod_cast h0
  have h16' : ((hpR5 16 : ℚ) : ℝ) ≤ 1 := by exact_mod_cast h16
  have h32' : ((hpR5 32 : ℚ) : ℝ) ≤ 1 := by exact_mod_cast h32
  have h48' : ((hpR5 48 : ℚ) : ℝ) ≤ 1 := by exact_mod_cast h48
  push_cast at a0 a16 a32 a48
  rw [Metric.mem_closedBall, dist_zero_right]
  have hre : |u.re| ≤ 1 := abs_le.2 ⟨by linarith, by linarith⟩
  have him : |u.im| ≤ 1 := abs_le.2 ⟨by linarith, by linarith⟩
  linarith [Complex.norm_le_abs_re_add_abs_im u]

/-- Every frontier point of `D″` is `V_k + t(V_{k+1} − V_k)` with `t ∈ [0, 1]`. -/
theorem frontier_Dout5 {z : ℂ} (hz : z ∈ frontier Dout5) :
    ∃ k : Fin 64, ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧ z = qtoC (vtx5 k) + (t : ℂ) * qtoC (dir5 k) := by
  rw [Dout5_closed.frontier_eq] at hz
  obtain ⟨hzD, hzi⟩ := hz
  obtain ⟨k, hk⟩ : ∃ k : Fin 64,
      (cR5 k : ℝ) * z.re + (sR5 k : ℝ) * z.im = (hpR5 k : ℝ) := by
    by_contra hne
    push Not at hne
    apply hzi
    have hopen : IsOpen {u : ℂ | ∀ k : Fin 64,
        (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im < (hpR5 k : ℝ)} := by
      have : {u : ℂ | ∀ k : Fin 64, (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im < (hpR5 k : ℝ)} =
          ⋂ k : Fin 64, {u : ℂ | (cR5 k : ℝ) * u.re + (sR5 k : ℝ) * u.im < (hpR5 k : ℝ)} := by
        ext u; simp
      rw [this]
      exact isOpen_iInter_of_finite fun k => isOpen_lt (by fun_prop) continuous_const
    exact interior_maximal (fun u hu k => (hu k).le) hopen
      (fun k => lt_of_le_of_ne (hzD k) (hne k))
  obtain ⟨gA1, gA2, gdet, gs1, gs2⟩ := geom_checks k
  obtain ⟨gB1, gB2, -, -, -⟩ := geom_checks (k + 1)
  rw [add_sub_cancel_right] at gB1
  -- real versions
  set A := vtx5 k
  set B := vtx5 (k + 1)
  set d := dir5 k
  have hd1 : d.1 = B.1 - A.1 := rfl
  have hd2 : d.2 = B.2 - A.2 := rfl
  have rA1 : (cR5 (k - 1) : ℝ) * A.1 + (sR5 (k - 1) : ℝ) * A.2 = hpR5 (k - 1) := by
    exact_mod_cast gA1
  have rA2 : (cR5 k : ℝ) * A.1 + (sR5 k : ℝ) * A.2 = hpR5 k := by exact_mod_cast gA2
  have rB1 : (cR5 k : ℝ) * B.1 + (sR5 k : ℝ) * B.2 = hpR5 k := by exact_mod_cast gB1
  have rB2 : (cR5 (k + 1) : ℝ) * B.1 + (sR5 (k + 1) : ℝ) * B.2 = hpR5 (k + 1) := by
    exact_mod_cast gB2
  have rdet : (cR5 k : ℝ) * d.2 - (sR5 k : ℝ) * d.1 ≠ 0 := by exact_mod_cast gdet
  have rs1 : (cR5 (k - 1) : ℝ) * d.1 + (sR5 (k - 1) : ℝ) * d.2 < 0 := by exact_mod_cast gs1
  have rs2 : 0 < (cR5 (k + 1) : ℝ) * d.1 + (sR5 (k + 1) : ℝ) * d.2 := by exact_mod_cast gs2
  have rd1 : ((d.1 : ℚ) : ℝ) = (B.1 : ℝ) - (A.1 : ℝ) := by rw [hd1]; push_cast; ring
  have rd2 : ((d.2 : ℚ) : ℝ) = (B.2 : ℝ) - (A.2 : ℝ) := by rw [hd2]; push_cast; ring
  -- `d` is orthogonal to the normal `k`
  have horth : (cR5 k : ℝ) * d.1 + (sR5 k : ℝ) * d.2 = 0 := by
    rw [rd1, rd2]; linarith
  set c : ℝ := (cR5 k : ℝ)
  set s : ℝ := (sR5 k : ℝ)
  set X : ℝ := z.re - A.1
  set Y : ℝ := z.im - A.2
  have hXY : c * X + s * Y = 0 := by simp only [X, Y]; linarith
  set t : ℝ := (c * Y - s * X) / (c * d.2 - s * d.1) with ht
  have hx : z.re = A.1 + t * d.1 := by
    have e : X * (c * d.2 - s * d.1) = d.1 * (c * Y - s * X) := by
      linear_combination (d.2 : ℝ) * hXY - Y * horth
    have : X = t * d.1 := by
      rw [ht, div_mul_eq_mul_div, eq_div_iff rdet]; linarith
    simp only [X] at this; linarith
  have hy : z.im = A.2 + t * d.2 := by
    have e : Y * (c * d.2 - s * d.1) = d.2 * (c * Y - s * X) := by
      linear_combination (-(d.1 : ℝ)) * hXY + X * horth
    have : Y = t * d.2 := by
      rw [ht, div_mul_eq_mul_div, eq_div_iff rdet]; linarith
    simp only [Y] at this; linarith
  have hk1 := hzD (k - 1)
  have hk2 := hzD (k + 1)
  rw [hx, hy] at hk1 hk2
  refine ⟨k, t, ?_, ?_, ?_⟩
  · -- `t (n_{k−1}·d) ≤ 0` with `n_{k−1}·d < 0`
    have : t * ((cR5 (k - 1) : ℝ) * d.1 + (sR5 (k - 1) : ℝ) * d.2) ≤ 0 := by nlinarith
    by_contra hneg
    push Not at hneg
    nlinarith
  · -- `(t − 1)(n_{k+1}·d) ≤ 0` with `n_{k+1}·d > 0`
    have hB : (cR5 (k + 1) : ℝ) * (A.1 + d.1) + (sR5 (k + 1) : ℝ) * (A.2 + d.2) =
        hpR5 (k + 1) := by rw [rd1, rd2]; linarith
    have : (t - 1) * ((cR5 (k + 1) : ℝ) * d.1 + (sR5 (k + 1) : ℝ) * d.2) ≤ 0 := by nlinarith
    by_contra hgt
    push Not at hgt
    nlinarith
  · apply Complex.ext
    · simp [qtoC, hx]; rfl
    · simp [qtoC, hy]; rfl

/-! #### Part 3: the edges -/

/-- `p(u) = P(u)/u² = c₂ + c₃u + c₄u² + c₅u³`. -/
noncomputable def pc5 (u : ℂ) : ℂ :=
  (c5K 0 : ℂ) + (c5K 1 : ℂ) * u + (c5K 2 : ℂ) * u ^ 2 + (c5K 3 : ℂ) * u ^ 3

/-- The coefficients of `p(A + t d) = P₀ + P₁t + P₂t² + P₃t³`. -/
def eP0 (A : ℚ × ℚ) : ℚ × ℚ :=
  qadd (qadd (c5K 0, 0) (qsmul (c5K 1) A))
    (qadd (qsmul (c5K 2) (qmul A A)) (qsmul (c5K 3) (qmul (qmul A A) A)))
def eP1 (A d : ℚ × ℚ) : ℚ × ℚ :=
  qadd (qsmul (c5K 1) d) (qadd (qsmul (2 * c5K 2) (qmul A d)) (qsmul (3 * c5K 3) (qmul (qmul A A) d)))
def eP2 (A d : ℚ × ℚ) : ℚ × ℚ :=
  qadd (qsmul (c5K 2) (qmul d d)) (qsmul (3 * c5K 3) (qmul A (qmul d d)))
def eP3 (d : ℚ × ℚ) : ℚ × ℚ := qsmul (c5K 3) (qmul (qmul d d) d)

def qdot (x y : ℚ × ℚ) : ℚ := x.1 * y.1 + x.2 * y.2

/-- The coefficients of `q² − |p(A + t d)|²` in powers of `t`. -/
def gC5 (A d : ℚ × ℚ) : Fin 7 → ℚ :=
  ![q5 ^ 2 - qdot (eP0 A) (eP0 A), -(2 * qdot (eP0 A) (eP1 A d)),
    -(2 * qdot (eP0 A) (eP2 A d) + qdot (eP1 A d) (eP1 A d)),
    -(2 * qdot (eP0 A) (eP3 d) + 2 * qdot (eP1 A d) (eP2 A d)),
    -(2 * qdot (eP1 A d) (eP3 d) + qdot (eP2 A d) (eP2 A d)),
    -(2 * qdot (eP2 A d) (eP3 d)), -qdot (eP3 d) (eP3 d)]

/-- The Bernstein coefficients of a polynomial of degree 6:
`b_i = Σ_{j ≤ i} C(i, j)/C(6, j) g_j`. -/
def bern6 (g : Fin 7 → ℚ) : Fin 7 → ℚ :=
  ![g 0, g 0 + g 1 / 6, g 0 + g 1 / 3 + g 2 / 15, g 0 + g 1 / 2 + g 2 / 5 + g 3 / 20,
    g 0 + 2 * g 1 / 3 + 2 * g 2 / 5 + g 3 / 5 + g 4 / 15,
    g 0 + 5 * g 1 / 6 + 2 * g 2 / 3 + g 3 / 2 + g 4 / 3 + g 5 / 6,
    g 0 + g 1 + g 2 + g 3 + g 4 + g 5 + g 6]

/-- Nonnegative Bernstein coefficients give a nonnegative polynomial on `[0, 1]`. -/
theorem bern6_nonneg (g : Fin 7 → ℚ) (hb : ∀ i, 0 ≤ bern6 g i) {t : ℝ} (h0 : 0 ≤ t)
    (h1 : t ≤ 1) :
    0 ≤ (g 0 : ℝ) + g 1 * t + g 2 * t ^ 2 + g 3 * t ^ 3 + g 4 * t ^ 4 + g 5 * t ^ 5 +
      g 6 * t ^ 6 := by
  have hb' : ∀ i, (0 : ℝ) ≤ (bern6 g i : ℝ) := fun i => by exact_mod_cast hb i
  have e : (g 0 : ℝ) + g 1 * t + g 2 * t ^ 2 + g 3 * t ^ 3 + g 4 * t ^ 4 + g 5 * t ^ 5 +
      g 6 * t ^ 6 =
      (bern6 g 0 : ℝ) * (1 - t) ^ 6 + 6 * (bern6 g 1 : ℝ) * t * (1 - t) ^ 5 +
      15 * (bern6 g 2 : ℝ) * t ^ 2 * (1 - t) ^ 4 + 20 * (bern6 g 3 : ℝ) * t ^ 3 * (1 - t) ^ 3 +
      15 * (bern6 g 4 : ℝ) * t ^ 4 * (1 - t) ^ 2 + 6 * (bern6 g 5 : ℝ) * t ^ 5 * (1 - t) +
      (bern6 g 6 : ℝ) * t ^ 6 := by
    simp [bern6]
    ring
  rw [e]
  have u : (0 : ℝ) ≤ 1 - t := by linarith
  have := hb' 0; have := hb' 1; have := hb' 2; have := hb' 3; have := hb' 4; have := hb' 5
  have := hb' 6
  positivity

/-- **On an edge with nonnegative Bernstein coefficients, `|p| ≤ q`.** -/
theorem edge_bound (A d : ℚ × ℚ) (hb : ∀ i, 0 ≤ bern6 (gC5 A d) i) {t : ℝ} (h0 : 0 ≤ t)
    (h1 : t ≤ 1) : ‖pc5 (qtoC A + (t : ℂ) * qtoC d)‖ ≤ (q5 : ℝ) := by
  set z := pc5 (qtoC A + (t : ℂ) * qtoC d)
  have hz : z = qtoC (eP0 A) + ((t : ℝ) : ℂ) * qtoC (eP1 A d) +
      ((t ^ 2 : ℝ) : ℂ) * qtoC (eP2 A d) + ((t ^ 3 : ℝ) : ℂ) * qtoC (eP3 d) := by
    simp only [z, pc5, eP0, eP1, eP2, eP3, qtoC_qadd, qtoC_qsmul, qtoC_qmul, qtoC_real]
    push_cast
    ring
  have hre : z.re = ((eP0 A).1 : ℝ) + t * (eP1 A d).1 + t ^ 2 * (eP2 A d).1 +
      t ^ 3 * (eP3 d).1 := by
    rw [hz]; simp only [Complex.add_re, Complex.re_ofReal_mul, qtoC_re]
  have him : z.im = ((eP0 A).2 : ℝ) + t * (eP1 A d).2 + t ^ 2 * (eP2 A d).2 +
      t ^ 3 * (eP3 d).2 := by
    rw [hz]; simp only [Complex.add_im, Complex.im_ofReal_mul, qtoC_im]
  have hpos := bern6_nonneg (gC5 A d) hb h0 h1
  have key : (q5 : ℝ) ^ 2 - ‖z‖ ^ 2 =
      (gC5 A d 0 : ℝ) + gC5 A d 1 * t + gC5 A d 2 * t ^ 2 + gC5 A d 3 * t ^ 3 +
        gC5 A d 4 * t ^ 4 + gC5 A d 5 * t ^ 5 + gC5 A d 6 * t ^ 6 := by
    rw [Complex.sq_norm, Complex.normSq_apply, hre, him]
    simp only [gC5, qdot, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    push_cast
    ring
  have hq : (0 : ℝ) ≤ (q5 : ℝ) := by exact_mod_cast q5_nonneg
  nlinarith [norm_nonneg z]

/-- The Bernstein checks on the 64 edges. -/
theorem edge_checks : ∀ k : Fin 64, ∀ i : Fin 7, 0 ≤ bern6 (gC5 (vtx5 k) (dir5 k)) i := by
  decide +kernel

/-! #### Part 4: the maximum modulus principle -/

/-- **The certificate holds.** -/
theorem k5_certificate : K5Certificate := by
  intro u hu hD
  have hD2 := mem_Dout5 hu hD
  have hp : ‖pc5 u‖ ≤ (q5 : ℝ) := by
    refine Complex.norm_le_of_forall_mem_frontier_norm_le Dout5_bounded
      (Differentiable.diffContOnCl (by unfold pc5; fun_prop)) (fun z hz => ?_)
      (subset_closure hD2)
    obtain ⟨k, t, h0, h1, rfl⟩ := frontier_Dout5 hz
    exact edge_bound _ _ (edge_checks k) h0 h1
  have hP : P5 u = u ^ 2 * pc5 u := by
    simp [P5, pc5, Fin.sum_univ_four]
    ring
  rw [hP, norm_mul, norm_pow]
  have := mul_le_mul_of_nonneg_left hp (pow_nonneg (norm_nonneg u) 2)
  linarith

/-! ### 10.6 The reduction -/

/-- The two-point grid of §9.3 supplies `C̄₁ ≤ 6.749476` for the shell sum. -/
theorem grid_shells {C shell : Fin 2 → ℝ} {C0 R0 : ℝ} (hC : ∀ j, C j ≤ (cClUp j : ℝ)) (hs : ∀ j, shell j ≤ C j * (wCl j : ℝ) * C0 * R0 / 2) :
    ∑ j, shell j ≤ (∑ j, C j * (wCl j : ℝ)) * C0 * R0 / 2 ∧
      ∑ j, C j * (wCl j : ℝ) ≤ (cbarE : ℝ) := by
  refine ⟨?_, classical_average_le hC⟩
  have h := Finset.sum_le_sum fun j (_ : j ∈ Finset.univ) => hs j
  have he : ∑ j, C j * (wCl j : ℝ) * C0 * R0 / 2 = (∑ j, C j * (wCl j : ℝ)) * C0 * R0 / 2 := by
    rw [Finset.sum_mul, Finset.sum_mul, Finset.sum_div]
  linarith

/-- The analytic inputs of Result F, as hypotheses. The sizes `minor`, `diag`, `major`,
`shellSum` are normalised by `2NL²`, `ms l` by `2NL^{2l}`, and `minorPart`, `cross K` by `2NL⁵`. -/
structure GoldbachLinnikK5 extends K5Constants where
  /-- The conclusion: every sufficiently large even integer is a sum of two primes and exactly
  five powers of `2`. -/
  Rep : Prop
  /-- `Admissible`: `∫_{𝔪 ∩ E′} |S(α)|² dα = o(N)` for `E′ = {α : G(α)/L ∉ D}`. -/
  Admissible : Prop
  /-- The averaged sieve constant in the `|u|²` price. -/
  Cbar : ℝ
  Cbar_le : Cbar ≤ 7070305 / 10 ^ 6
  minor : ℝ
  diag : ℝ
  major : ℝ
  shellSum : ℝ
  /-- (PR) The Parseval decomposition of `∫_𝔪 |S G|²`. -/
  decomp : minor ≤ diag + shellSum - major
  /-- (PR, L) The shells: `Σ_{h ≠ 0} r(h) R(h)` with the sieve bound for `R(h)` and the share of
  `Σ 𝔓(h) ∼ R₀L²`. -/
  shells : shellSum ≤ Cbar * C0 * R0 / 2
  /-- (PR) The major arcs at the selected `P = N^p`: the diagonal and the averaged subtraction. -/
  majorArcs : diag ≤ (1 - p) * Real.log 2 / 2 ∧ C0 * R0 ≤ major
  /-- The centred major-arc mean squares `∫_𝔐 |ŝ_l|²`, `l = 1, …, 4`. -/
  ms : Fin 4 → ℝ
  ms_nonneg : ∀ l, 0 ≤ ms l
  /-- (PR) The difference correlations on the major arcs with the singular-series averages, the
  exceptional classes and the zero shift give `𝒢_ll` from above. -/
  ms_le : ∀ l, ms l ≤ gram5 C0 R0 R l
  minorPart : ℝ
  cross : Fin 4 → ℝ
  /-- Cauchy–Schwarz on the major arcs with the split of `K`. -/
  cross_le : ∀ K, cross K ≤ Real.sqrt (ms (splitL5 K)) * Real.sqrt (ms (splitR5 K))
  /-- The minor arcs: with the certificate off `E′` (proved: `k5_certificate`), the price of
  `|u|²` (`∫_𝔪 |SG|²`), and the exceptional-set estimate on `E′`. -/
  minor_split : K5Certificate → Admissible → minorPart ≤ (q5 : ℝ) * minor
  /-- The exceptional-set estimate for the polygon complement. -/
  exceptional : Admissible
  /-- The criterion: the weighted sum is `≥ 2NL⁵(P(1) − minorPart − Σ_K |c_K| cross K − o(1))`;
  if this is positive, the count with exactly five powers is positive (`c₂, c₃, c₄ ≤ 0`). -/
  criterion : 0 < (P1five : ℝ) - minorPart - ∑ K, |(c5K K : ℝ)| * cross K → Rep

namespace GoldbachLinnikK5

variable (I : GoldbachLinnikK5)

/-- The `|u|²` price: the minor-arc mean square is at most `C̄₂′`. -/
theorem minor_le : I.minor ≤ c2bar I.Cbar I.R0 I.C0 (1 - I.p) := by
  have := I.decomp
  have := I.shells
  have := I.majorArcs.1
  have := I.majorArcs.2
  unfold c2bar
  nlinarith

/-- The weighted lower bound is at least `P(1)(1 − V)`. -/
theorem lower_ge :
    (P1five : ℝ) * (1 - value5 I.Cbar I.R0 I.C0 I.p I.ms) ≤
      (P1five : ℝ) - I.minorPart - ∑ K, |(c5K K : ℝ)| * I.cross K := by
  have hq : (0 : ℝ) ≤ (q5 : ℝ) := by exact_mod_cast q5_nonneg
  have h1 : I.minorPart ≤ (q5 : ℝ) * c2bar I.Cbar I.R0 I.C0 (1 - I.p) :=
    (I.minor_split k5_certificate I.exceptional).trans (mul_le_mul_of_nonneg_left I.minor_le hq)
  have h2 : ∑ K, |(c5K K : ℝ)| * I.cross K ≤
      ∑ K, |(c5K K : ℝ)| * (Real.sqrt (I.ms (splitL5 K)) * Real.sqrt (I.ms (splitR5 K))) :=
    Finset.sum_le_sum fun K _ => mul_le_mul_of_nonneg_left (I.cross_le K) (abs_nonneg _)
  have hP : (P1five : ℝ) = 1 := by exact_mod_cast P1five_eq
  unfold value5
  rw [hP, div_one]
  linarith

/-- **Result F.** The hypotheses give the conclusion. -/
theorem rep : I.Rep := by
  have hv := I.toK5Constants.value_lt_one I.Cbar_le I.ms_nonneg I.ms_le
  have hP : (P1five : ℝ) = 1 := by exact_mod_cast P1five_eq
  have h := I.lower_ge
  rw [hP] at h
  exact I.criterion (by rw [hP]; linarith)

/-- With `C̄₁ ≤ 6.749476` (the two-point grid of §9.3), `V ≤ 0.947458557`. -/
theorem value_le_cert (hC : I.Cbar ≤ (cbarE : ℝ)) :
    value5 I.Cbar I.R0 I.C0 I.p I.ms ≤ 947458557 / 10 ^ 9 :=
  I.toK5Constants.value_le_cert hC I.ms_nonneg I.ms_le

end GoldbachLinnikK5

/-! ## 11. The hypotheses are jointly satisfiable

Each structure has a member (with a true conclusion), so none of the reductions above is
vacuous through contradictory hypotheses. For the weighted criteria of (D) the member is built
from the cell-search claims, which are numerical statements outside this file: the remaining
hypotheses are consistent with them. The member for (F) needs no such claim: its certificate is
the theorem `k5_certificate`. -/

noncomputable example : GoldbachLinnikK7 where
  c1 := 0
  A3 := 0
  A4 := 0
  R0 := R0Lo
  C0 := 0
  nu := 0
  c1_nonneg := le_refl 0
  c1_le := by norm_num [c1Up]
  A3_le := by norm_num [A3Up]
  A4_le := by norm_num [A4Up]
  R0_ge := le_refl _
  R0_le := by norm_num [R0Lo, R0Up]
  C0_nonneg := le_refl 0
  C0_le := by norm_num [C0Up]
  nu_nonneg := le_refl 0
  nu_le := by norm_num [nuUp]
  Rep := True
  PairBound := fun _ _ => True
  MeanSquare := fun _ => True
  C := fun _ => 0
  minor := 0
  diag := 0
  major := 0
  shell := fun _ => 0
  level := fun _ => trivial
  certified := fun i => by
    have : (0 : ℚ) ≤ cUp i := by unfold cUp; positivity
    exact_mod_cast this
  decomp := by simp
  diagonal := by simp
  shell_le := fun _ _ _ => by simp
  major_ge := by simp
  meanSquare := fun _ _ => trivial
  jt := fun _ _ _ => trivial

noncomputable example : TwoPrimesSixLucas where
  Rep := True
  ShiftBound := fun _ _ => True
  C := fun _ => 0
  eps := 0
  ALB := 0
  ML24 := ML24Low
  ML15 := ML15Low
  energy := 61 / 100 * (dB : ℝ)
  certified := fun i => by
    have : (0 : ℚ) ≤ cUp i := by unfold cUp; positivity
    exact_mod_cast this
  eps_nonneg := le_refl 0
  eps_le := by norm_num [reserve]
  ALB_nonneg := le_refl 0
  ALB_le := by norm_num
  ML24_ge := le_refl _
  ML15_ge := le_refl _
  level := fun _ => trivial
  energy_le := fun _ _ => by simp
  assembly := fun _ _ => trivial

noncomputable example : RomanovClassCap where
  PairBound := fun _ _ => True
  C := fun _ => 0
  eps := 0
  T := 0
  Y := 0
  shell := fun _ => 0
  certified := fun i => by
    have : (0 : ℚ) ≤ cUp i := by unfold cUp; positivity
    exact_mod_cast this
  eps_nonneg := le_refl 0
  T_nonneg := le_refl 0
  level := fun _ => trivial
  shell_le := fun _ _ _ => by simp
  decomp := by simp

/-- Constants of the weighted criterion at the stored heads. -/
noncomputable def k6Example : K6Constants where
  C0 := C0Lo
  R0 := rpartS
  p := 4 / 9
  R := fun m => hdS m
  head := fun m => hdS m
  head0 := rpartS
  C0_ge := le_refl _
  C0_le := by exact_mod_cast (by norm_num [C0Lo, C0Up] : C0Lo ≤ C0Up)
  R0_le := by exact_mod_cast (by norm_num [rpartS, R0Up] : rpartS ≤ R0Up)
  p_nonneg := by norm_num
  p_le := le_refl _
  one_sub_p_le := by norm_num
  head_ge := fun _ => by linarith
  head_le := fun _ => by linarith
  head0_ge := by linarith
  avg_ge := fun _ => le_refl _
  avg_le := fun _ => by linarith

noncomputable example (h : CellClaim (Wsq wtB) (Pc cB)) : WeightedK6 (fun _ => B6) wtB cB :=
  { k6Example with
    Rep := True
    C1d := fun _ => (B6 : ℝ)
    C1d_le := fun _ => le_refl _
    sigma := majorR k6Example.C0 k6Example.p k6Example.R wtB + 0
    majorPart := majorR k6Example.C0 k6Example.p k6Example.R wtB
    minor := 0
    decomp := le_refl _
    major_le := le_refl _
    cells := h
    minor_le := fun c' _ =>
      k6Example.cost_nonneg (C1d := fun _ => (B6 : ℝ)) (fun _ => by norm_num [B6]) c'
    criterion := fun _ => trivial }

noncomputable example (hA : CellClaim (Wsq wtA) (Pc cA)) (h6 : CellClaim Six (Pc c6)) :
    OneSidedK6 :=
  { k6Example with
    Rep := True
    C1d := fun d => (c1dUp d : ℝ)
    C1d_le := fun _ => le_refl _
    sigma := majorR k6Example.C0 k6Example.p k6Example.R wtA + 0
    majorPart := majorR k6Example.C0 k6Example.p k6Example.R wtA
    minor := 0
    decomp := le_refl _
    major_le := le_refl _
    cells := hA
    minor_le := fun c' _ =>
      k6Example.cost_nonneg (C1d := fun d => (c1dUp d : ℝ))
        (fun m => by exact_mod_cast c1dUp_ge_two m) c'
    criterion := fun _ => trivial
    RepExact := True
    ms3 := k6Example.C0 * k6Example.R 7 - 1 + 0
    minor6 := 0
    cells6 := h6
    minor6_le := fun c' _ =>
      k6Example.cost_nonneg (C1d := fun d => (c1dUp d : ℝ))
        (fun m => by exact_mod_cast c1dUp_ge_two m) c'
    ms3_le := le_refl _
    oneSided := fun _ _ _ _ _ _ _ => trivial }

noncomputable example : GoldbachLinnikK6 where
  c1 := c1E
  A3 := A3E
  R0 := R0Up
  C0 := C0Up
  p := 4 / 9
  c1_nonneg := by norm_num [c1E]
  c1_le := le_refl _
  A3_le := le_refl _
  R0_nonneg := by norm_num [R0Up]
  R0_le := le_refl _
  C0_nonneg := by norm_num [C0Up]
  C0_le := le_refl _
  p_ge := by norm_num [pLoE]
  Rep := True
  Admissible := fun _ => True
  MeanSquare := fun _ => True
  PairBound := fun j c => (cClUp j : ℝ) ≤ c
  C := fun j => (cClUp j : ℝ)
  minor := 0
  diag := 0
  major := (C0Up : ℝ) * (R0Up : ℝ)
  shell := fun j => (cClUp j : ℝ) * (wCl j : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2
  level := fun _ => le_refl _
  certified := fun _ => le_refl _
  decomp := by
    show (0 : ℝ) ≤ 0 + ∑ j, (cClUp j : ℝ) * (wCl j : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2 -
      (C0Up : ℝ) * (R0Up : ℝ)
    have hw : ∑ j, (wCl j : ℝ) = 1 := by exact_mod_cast sum_wCl
    have hc : ∀ j, (2 : ℝ) ≤ (cClUp j : ℝ) := by
      intro j
      have : (2 : ℚ) ≤ cClUp j := by
        fin_cases j <;> simp [cClUp, cCl1, cUp, cUpNum] <;> norm_num
      exact_mod_cast this
    have hRC : (0 : ℝ) ≤ (C0Up : ℝ) * (R0Up : ℝ) := by norm_num [C0Up, R0Up]
    have hs : ∑ j, (C0Up : ℝ) * (R0Up : ℝ) * (wCl j : ℝ) ≤
        ∑ j, (cClUp j : ℝ) * (wCl j : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2 := by
      apply Finset.sum_le_sum
      intro j _
      have hw0 : (0 : ℝ) ≤ (wCl j : ℝ) := by exact_mod_cast wCl_nonneg j
      have := mul_le_mul_of_nonneg_right (hc j) (mul_nonneg hRC hw0)
      nlinarith
    rw [← Finset.mul_sum, hw] at hs
    linarith
  shell_le := fun j c (hc : (cClUp j : ℝ) ≤ c) => by
    have hw0 : (0 : ℝ) ≤ (wCl j : ℝ) := by exact_mod_cast wCl_nonneg j
    have hRC : (0 : ℝ) ≤ (C0Up : ℝ) * (R0Up : ℝ) := by norm_num [C0Up, R0Up]
    have := mul_le_mul_of_nonneg_right hc (mul_nonneg hw0 hRC)
    show (cClUp j : ℝ) * (wCl j : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2 ≤
      c * (wCl j : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2
    nlinarith
  majorArcs := by
    refine ⟨?_, le_refl _⟩
    have := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
    linarith
  exceptional := trivial
  meanSquare := fun _ _ _ => trivial
  jt := fun _ _ _ => trivial

noncomputable example : GoldbachLinnikK5 where
  R0 := R0Up
  C0 := C0Up
  p := 4 / 9
  R := fun l => (RUp5 l : ℝ)
  R0_nonneg := by norm_num [R0Up]
  R0_le := le_refl _
  C0_nonneg := by norm_num [C0Up]
  C0_le := le_refl _
  p_ge := by norm_num [pLoE]
  R_le := fun _ => le_refl _
  Rep := True
  Admissible := True
  Cbar := cbarE
  Cbar_le := by norm_num [cbarE]
  minor := c2bar cbarE R0Up C0Up (1 - 4 / 9)
  diag := (1 - 4 / 9) * Real.log 2 / 2
  major := (C0Up : ℝ) * (R0Up : ℝ)
  shellSum := (cbarE : ℝ) * (C0Up : ℝ) * (R0Up : ℝ) / 2
  decomp := by unfold c2bar; ring_nf; exact le_refl _
  shells := le_refl _
  majorArcs := ⟨le_refl _, le_refl _⟩
  ms := gram5 C0Up R0Up fun l => (RUp5 l : ℝ)
  ms_nonneg := fun l => by
    have hl := Real.log_nonneg (show (1 : ℝ) ≤ 2 by norm_num)
    fin_cases l <;> simp [gram5, RUp5, head5, tail5, C0Up, R0Up] <;> norm_num
    linarith
  ms_le := fun _ => le_refl _
  minorPart := (q5 : ℝ) * c2bar cbarE R0Up C0Up (1 - 4 / 9)
  cross := fun K => Real.sqrt (gram5 C0Up R0Up (fun l => (RUp5 l : ℝ)) (splitL5 K)) *
    Real.sqrt (gram5 C0Up R0Up (fun l => (RUp5 l : ℝ)) (splitR5 K))
  cross_le := fun _ => le_refl _
  minor_split := fun _ _ => le_refl _
  exceptional := trivial
  criterion := fun _ => trivial

end ResidueSizeStratification

/-! ## Axioms -/

#print axioms ResidueSizeStratification.cbarUp_le
#print axioms ResidueSizeStratification.cbarUp_gt
#print axioms ResidueSizeStratification.cUp_one_le
#print axioms ResidueSizeStratification.sum_wA
#print axioms ResidueSizeStratification.wA_eq
#print axioms ResidueSizeStratification.wA_nonneg
#print axioms ResidueSizeStratification.stratified_average_le
#print axioms ResidueSizeStratification.log_two_le
#print axioms ResidueSizeStratification.JTConstants.jtLHS_le
#print axioms ResidueSizeStratification.jtProduct_at_certified
#print axioms ResidueSizeStratification.jtProduct_at_bound
#print axioms ResidueSizeStratification.jtProduct_at_threshold
#print axioms ResidueSizeStratification.jtProduct_above_threshold
#print axioms ResidueSizeStratification.JTConstants.jtLHS_certified
#print axioms ResidueSizeStratification.JTConstants.jtLHS_lt_one
#print axioms ResidueSizeStratification.GoldbachLinnikK7.Cbar_le
#print axioms ResidueSizeStratification.GoldbachLinnikK7.minor_le
#print axioms ResidueSizeStratification.GoldbachLinnikK7.rep
#print axioms ResidueSizeStratification.GoldbachLinnikK7.lhs_le
#print axioms ResidueSizeStratification.xL_eq_min
#print axioms ResidueSizeStratification.wL_nonneg
#print axioms ResidueSizeStratification.sum_wL
#print axioms ResidueSizeStratification.cthUp_le
#print axioms ResidueSizeStratification.cthUp_eq
#print axioms ResidueSizeStratification.cthUp_le6
#print axioms ResidueSizeStratification.cthUp_gt6
#print axioms ResidueSizeStratification.betaBar_le
#print axioms ResidueSizeStratification.betaBar_gt
#print axioms ResidueSizeStratification.marginE_pos
#print axioms ResidueSizeStratification.marginO_pos
#print axioms ResidueSizeStratification.marginE_pos'
#print axioms ResidueSizeStratification.marginO_pos'
#print axioms ResidueSizeStratification.margins_pos_rounded
#print axioms ResidueSizeStratification.uniform_margins_neg
#print axioms ResidueSizeStratification.TwoPrimesSixLucas.betaBar_le'
#print axioms ResidueSizeStratification.TwoPrimesSixLucas.betaBar_le_betaUp
#print axioms ResidueSizeStratification.TwoPrimesSixLucas.energy_le_betaBar
#print axioms ResidueSizeStratification.TwoPrimesSixLucas.energy_le_up
#print axioms ResidueSizeStratification.TwoPrimesSixLucas.rep
#print axioms ResidueSizeStratification.RomanovClassCap.cap
#print axioms ResidueSizeStratification.class_cap_alpha_one
#print axioms ResidueSizeStratification.cap_order
#print axioms ResidueSizeStratification.abs_two_pow_sub_lt
#print axioms ResidueSizeStratification.two_pow_sub_ne_zero
#print axioms ResidueSizeStratification.abs_two_pow_sub_lt_of_le
#print axioms ResidueSizeStratification.lucas_mod_two
#print axioms ResidueSizeStratification.lucas_even_iff
#print axioms ResidueSizeStratification.lucas_pos
#print axioms ResidueSizeStratification.lucas_lt
#print axioms ResidueSizeStratification.abs_lucas_sub_lt
#print axioms ResidueSizeStratification.lucas_sub_ne_zero
#print axioms ResidueSizeStratification.lucas_sub_even
#print axioms ResidueSizeStratification.JTConstants.R0_nonneg
#print axioms ResidueSizeStratification.wD_nonneg
#print axioms ResidueSizeStratification.cUp_le_c1up6
#print axioms ResidueSizeStratification.profile_le
#print axioms ResidueSizeStratification.c1dUp_ge_two
#print axioms ResidueSizeStratification.inD_conj
#print axioms ResidueSizeStratification.Pc_conj
#print axioms ResidueSizeStratification.Wsq_conj
#print axioms ResidueSizeStratification.Six_conj
#print axioms ResidueSizeStratification.thS_near
#print axioms ResidueSizeStratification.hhS_le
#print axioms ResidueSizeStratification.norm_le_of_inD
#print axioms ResidueSizeStratification.pos_on_D
#print axioms ResidueSizeStratification.RLo_nonneg
#print axioms ResidueSizeStratification.K6Constants.R_le
#print axioms ResidueSizeStratification.K6Constants.R_ge
#print axioms ResidueSizeStratification.K6Constants.diag_le
#print axioms ResidueSizeStratification.K6Constants.kp_le
#print axioms ResidueSizeStratification.K6Constants.cost_le
#print axioms ResidueSizeStratification.K6Constants.cost_nonneg
#print axioms ResidueSizeStratification.K6Constants.major_le
#print axioms ResidueSizeStratification.WeightedK6.sigma_le
#print axioms ResidueSizeStratification.WeightedK6.rep
#print axioms ResidueSizeStratification.XB_eq
#print axioms ResidueSizeStratification.S2_eq
#print axioms ResidueSizeStratification.S2_le
#print axioms ResidueSizeStratification.S2_margin
#print axioms ResidueSizeStratification.XB_lt
#print axioms ResidueSizeStratification.WeightedK6.rep_uniform
#print axioms ResidueSizeStratification.S2alt_le
#print axioms ResidueSizeStratification.cUp_one_le_B6alt
#print axioms ResidueSizeStratification.WeightedK6.rep_uniform_certified
#print axioms ResidueSizeStratification.XA_eq
#print axioms ResidueSizeStratification.S1_eq
#print axioms ResidueSizeStratification.S1_le
#print axioms ResidueSizeStratification.XA_lt
#print axioms ResidueSizeStratification.WeightedK6.rep_profile
#print axioms ResidueSizeStratification.Q1_eq
#print axioms ResidueSizeStratification.Q1_le
#print axioms ResidueSizeStratification.OneSidedK6.rep
#print axioms ResidueSizeStratification.log_two_le'
#print axioms ResidueSizeStratification.log_two_ge'
#print axioms ResidueSizeStratification.log2Up'_le
#print axioms ResidueSizeStratification.c2E_nonneg
#print axioms ResidueSizeStratification.b3E_sq_le
#print axioms ResidueSizeStratification.b3E_sq_gt
#print axioms ResidueSizeStratification.b3E_le
#print axioms ResidueSizeStratification.b3E_nonneg
#print axioms ResidueSizeStratification.b3E_lt_one
#print axioms ResidueSizeStratification.b3E_sq_le_log2Up
#print axioms ResidueSizeStratification.b3E_sq_le_four_ninths
#print axioms ResidueSizeStratification.b3E_p_slack
#print axioms ResidueSizeStratification.b3E_cbar_threshold
#print axioms ResidueSizeStratification.b3E_cbar_above
#print axioms ResidueSizeStratification.b3E_c1_above
#print axioms ResidueSizeStratification.JTConstants6.c2bar_le
#print axioms ResidueSizeStratification.JTConstants6.bracket3_le
#print axioms ResidueSizeStratification.JTConstants6.bracket3_le_cert
#print axioms ResidueSizeStratification.JTConstants6.bracket3_nonneg
#print axioms ResidueSizeStratification.JTConstants6.bracket3_sq_le
#print axioms ResidueSizeStratification.JTConstants6.jtLHS6_le
#print axioms ResidueSizeStratification.JTConstants6.jtLHS6_lt_one
#print axioms ResidueSizeStratification.wCl_nonneg
#print axioms ResidueSizeStratification.sum_wCl
#print axioms ResidueSizeStratification.cbarClUp_le
#print axioms ResidueSizeStratification.cbarClUp_gt
#print axioms ResidueSizeStratification.classical_average_le
#print axioms ResidueSizeStratification.GoldbachLinnikK6.Cbar_le
#print axioms ResidueSizeStratification.GoldbachLinnikK6.minor_le
#print axioms ResidueSizeStratification.GoldbachLinnikK6.rep
#print axioms ResidueSizeStratification.GoldbachLinnikK6.lhs_le
#print axioms ResidueSizeStratification.GoldbachLinnikK6.bracket3_sq_le
#print axioms ResidueSizeStratification.log_two_le_ln2Hi5
#print axioms ResidueSizeStratification.ln2Hi5_le
#print axioms ResidueSizeStratification.P1five_eq
#print axioms ResidueSizeStratification.c5K_signs
#print axioms ResidueSizeStratification.q5_nonneg
#print axioms ResidueSizeStratification.GUp5_pos
#print axioms ResidueSizeStratification.gamUp5_nonneg
#print axioms ResidueSizeStratification.gamUp5_sq
#print axioms ResidueSizeStratification.gamUp5_tight
#print axioms ResidueSizeStratification.V5_eq
#print axioms ResidueSizeStratification.V5_le
#print axioms ResidueSizeStratification.V5_margin
#print axioms ResidueSizeStratification.V5_lt_one_cert
#print axioms ResidueSizeStratification.V5_sub
#print axioms ResidueSizeStratification.V5_mono
#print axioms ResidueSizeStratification.V5_at_max
#print axioms ResidueSizeStratification.V5_above
#print axioms ResidueSizeStratification.V5_lt_one
#print axioms ResidueSizeStratification.V5_refined
#print axioms ResidueSizeStratification.V5_uniform
#print axioms ResidueSizeStratification.K5Constants.gram_le
#print axioms ResidueSizeStratification.K5Constants.c2bar_le
#print axioms ResidueSizeStratification.K5Constants.cs_le
#print axioms ResidueSizeStratification.K5Constants.value_le
#print axioms ResidueSizeStratification.K5Constants.value_lt_one
#print axioms ResidueSizeStratification.K5Constants.value_le_cert
#print axioms ResidueSizeStratification.grid_shells
#print axioms ResidueSizeStratification.GoldbachLinnikK5.minor_le
#print axioms ResidueSizeStratification.GoldbachLinnikK5.lower_ge
#print axioms ResidueSizeStratification.GoldbachLinnikK5.rep
#print axioms ResidueSizeStratification.GoldbachLinnikK5.value_le_cert
#print axioms ResidueSizeStratification.sqrt_between
#print axioms ResidueSizeStratification.cos_sin_pi_div_32_bounds
#print axioms ResidueSizeStratification.om5_pow
#print axioms ResidueSizeStratification.norm_om5
#print axioms ResidueSizeStratification.norm_wQ5
#print axioms ResidueSizeStratification.om5_sub_w
#print axioms ResidueSizeStratification.qtoC_wpow5
#print axioms ResidueSizeStratification.om5_pow_sub
#print axioms ResidueSizeStratification.trig_checks
#print axioms ResidueSizeStratification.mem_Dout5
#print axioms ResidueSizeStratification.geom_checks
#print axioms ResidueSizeStratification.axis_checks
#print axioms ResidueSizeStratification.Dout5_closed
#print axioms ResidueSizeStratification.Dout5_bounded
#print axioms ResidueSizeStratification.frontier_Dout5
#print axioms ResidueSizeStratification.bern6_nonneg
#print axioms ResidueSizeStratification.edge_bound
#print axioms ResidueSizeStratification.edge_checks
#print axioms ResidueSizeStratification.k5_certificate

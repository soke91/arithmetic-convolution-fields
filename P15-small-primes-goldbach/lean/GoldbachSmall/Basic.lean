import Mathlib

/-!
# Elementary core of `P15-small-primes-goldbach.tex`

The analytic inputs of the paper (GRH, pair correlation, the circle-method estimates, the
linear sieve, the binary Goldbach verification, the computer-assisted inequality) are never
assumed globally.  Where a theorem needs one of them, it is an explicit hypothesis.
-/

namespace GoldbachSmall

open Finset

/-! ## Local factors of the singular series (Section 8, (8.1); Lemmas 2.1, 9.3, 9.4) -/

/-- `p ∤ N`, `p > 2`: `1 - g_N(p)/p = (1 - 1/p)(1 + (p-1)^{-3})` with `g_N(p) = 1 - (p-1)^{-2}`. -/
theorem local_factor_coprime (p : ℝ) (hp : 2 < p) :
    1 - (1 - 1 / (p - 1) ^ 2) / p = (1 - 1 / p) * (1 + 1 / (p - 1) ^ 3) := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h0 : p ≠ 0 := by linarith
  field_simp
  ring

/-- `p ∣ N`, `p > 2`: `1 - g_N(p)/p = (1 - 1/p)(1 - (p-1)^{-2})` with `g_N(p) = p/(p-1)`. -/
theorem local_factor_dvd (p : ℝ) (hp : 2 < p) :
    1 - (p / (p - 1)) / p = (1 - 1 / p) * (1 - 1 / (p - 1) ^ 2) := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h0 : p ≠ 0 := by linarith
  field_simp
  ring

/-- The binary local factor (Lemma 9.3): `1 - 1/(p-1) = (1 - 1/p)(1 - (p-1)^{-2})`. -/
theorem binary_local_factor (p : ℝ) (hp : 2 < p) :
    1 - 1 / (p - 1) = (1 - 1 / p) * (1 - 1 / (p - 1) ^ 2) := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h0 : p ≠ 0 := by linarith
  field_simp
  ring

/-- The factor identity used in Lemma 9.4:
`(1 - (p-1)^{-2})(1 + 1/((p-1)(p-2))) = 1 + (p-1)^{-3}`. -/
theorem chen_local_factor (p : ℝ) (hp : 2 < p) :
    (1 - 1 / (p - 1) ^ 2) * (1 + 1 / ((p - 1) * (p - 2))) = 1 + 1 / (p - 1) ^ 3 := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h2 : p - 2 ≠ 0 := by linarith
  field_simp
  ring

/-- The binary singular-series factor at `p ∣ h`, `p > 2` (Lemma 2.1(i)):
`p/(p-1) = (1 - (p-1)^{-2}) (p-1)/(p-2)`. -/
theorem twin_local_factor (p : ℝ) (hp : 2 < p) :
    p / (p - 1) = (1 - 1 / (p - 1) ^ 2) * ((p - 1) / (p - 2)) := by
  have h1 : p - 1 ≠ 0 := by linarith
  have h2 : p - 2 ≠ 0 := by linarith
  field_simp
  ring

/-! ## Proposition 1.9: a small third prime gives sums of two primes in short intervals -/

/-- If `M + 1 = p₁ + p₂ + p₃` with primes and `p₃ ≤ U`, `M` even, then some sum of two primes
`a + b` lies in `[M + 1 - U, M]`. -/
theorem ternary_converse (M U p₁ p₂ p₃ : ℕ) (hM : Even M) (h₁ : p₁.Prime) (h₂ : p₂.Prime)
    (h₃ : p₃.Prime) (hsum : M + 1 = p₁ + p₂ + p₃) (hU : p₃ ≤ U) :
    ∃ a b : ℕ, a.Prime ∧ b.Prime ∧ M + 1 ≤ a + b + U ∧ a + b ≤ M := by
  rcases h₃.eq_two_or_odd' with h3 | h3
  · -- `p₃ = 2`: then `p₁ + p₂ = M - 1` is odd, so one of them is `2`.
    subst h3
    have hodd : ¬ Even (p₁ + p₂) := by
      intro he
      have : Even (M + 1) := by
        rw [hsum]; exact he.add (by decide)
      exact (Nat.not_even_iff_odd.mpr (hM.add_one)) this
    rcases h₁.eq_two_or_odd' with e1 | o1
    · subst e1
      refine ⟨3, p₂, Nat.prime_three, h₂, by omega, by omega⟩
    · rcases h₂.eq_two_or_odd' with e2 | o2
      · subst e2
        refine ⟨3, p₁, Nat.prime_three, h₁, by omega, by omega⟩
      · exact absurd (o1.add_odd o2) hodd
  · have hp3 : 1 ≤ p₃ := h₃.one_lt.le
    exact ⟨p₁, p₂, h₁, h₂, by omega, by omega⟩

/-! ## Proposition 1.4(b): the barrier at exponent 2 -/

/-- The even number in `{y + P + 1, y + P + 2}`. -/
def evenAfter (P y : ℕ) : ℕ := 2 * ((y + P + 2) / 2)

lemma evenAfter_bounds (P y : ℕ) : y + P + 1 ≤ evenAfter P y ∧ evenAfter P y ≤ y + P + 2 := by
  unfold evenAfter; omega

lemma evenAfter_even (P y : ℕ) : Even (evenAfter P y) := by
  unfold evenAfter; exact even_two_mul _

/-- `p(N) > P` in the form used here: no odd prime `m ≤ P` has `N - m` prime. -/
def NoSmallGoldbach (P N : ℕ) : Prop :=
  ∀ m : ℕ, m.Prime → m ≠ 2 → m ≤ P → ¬ (N - m).Prime

/-- If `(y, y + P]` has no prime, then `N = evenAfter P y` has `p(N) > P`. -/
theorem barrier_pointwise (P y : ℕ) (hy : ∀ n, y < n → n ≤ y + P → ¬ n.Prime) :
    NoSmallGoldbach P (evenAfter P y) := by
  intro m hm hm2 hmP hprime
  have hb := evenAfter_bounds P y
  have hm3 : 3 ≤ m := by
    have := hm.two_le
    omega
  exact hy _ (by omega) (by omega) hprime

/-- The fibres of `y ↦ evenAfter P y` have at most two elements. -/
lemma evenAfter_fibre (P : ℕ) (S : Finset ℕ) (a : ℕ) :
    (S.filter (fun y => evenAfter P y = a)).card ≤ 2 := by
  have hsub : S.filter (fun y => evenAfter P y = a) ⊆ {a - P - 1, a - P - 2} := by
    intro y hy
    simp only [Finset.mem_filter] at hy
    have hb := evenAfter_bounds P y
    simp only [Finset.mem_insert, Finset.mem_singleton]
    omega
  calc (S.filter (fun y => evenAfter P y = a)).card ≤ ({a - P - 1, a - P - 2} : Finset ℕ).card :=
        Finset.card_le_card hsub
    _ ≤ 2 := Finset.card_le_two

open Classical in
/-- Proposition 1.4(b), counting form: if every `y ∈ S` has no prime in `(y, y + P]` and the
corresponding even numbers lie in `T`, then `#S ≤ 2 · #{N ∈ T : p(N) > P}`. -/
theorem barrier (P : ℕ) (S T : Finset ℕ)
    (hS : ∀ y ∈ S, ∀ n, y < n → n ≤ y + P → ¬ n.Prime)
    (hT : ∀ y ∈ S, evenAfter P y ∈ T) :
    S.card ≤ 2 * (T.filter (fun N => NoSmallGoldbach P N)).card := by
  classical
  have h1 : S.card ≤ 2 * (S.image (evenAfter P)).card :=
    Finset.card_le_mul_card_image (f := evenAfter P) S 2 (fun a _ => evenAfter_fibre P S a)
  have h2 : S.image (evenAfter P) ⊆ T.filter (fun N => NoSmallGoldbach P N) := by
    intro N hN
    obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp hN
    exact Finset.mem_filter.mpr ⟨hT y hy, barrier_pointwise P y (hS y hy)⟩
  calc S.card ≤ 2 * (S.image (evenAfter P)).card := h1
    _ ≤ 2 * (T.filter (fun N => NoSmallGoldbach P N)).card := by
        have := Finset.card_le_card h2
        omega

/-- The range condition of Proposition 1.4(b): `y ∈ (X, 2X - P - 2]` gives `N ∈ (X, 2X]`. -/
lemma evenAfter_range (X P y : ℕ) (h1 : X < y) (h2 : y + P + 2 ≤ 2 * X) :
    X < evenAfter P y ∧ evenAfter P y ≤ 2 * X := by
  have hb := evenAfter_bounds P y
  omega

/-! ## Proposition 1.4(c): the residue class modulo 3 -/

/-- Pointwise step of Proposition 1.4(c): if `(y, y + P + 3]` has no prime `≡ 1 (mod 3)`,
`N ≡ 2 (mod 6)` with `y + P < N ≤ y + P + 6` and `y ≥ 3`, then the only odd prime `m ≤ P` that
can have `N - m` prime is `m = 3`. -/
theorem mod3_pointwise (P y N m : ℕ) (hy3 : 3 ≤ y)
    (hy : ∀ n, y < n → n ≤ y + P + 3 → n.Prime → n % 3 ≠ 1)
    (hN1 : y + P < N) (hN2 : N ≤ y + P + 6) (hN6 : N % 6 = 2)
    (hm : m.Prime) (hm2 : m ≠ 2) (hmP : m ≤ P) (hprime : (N - m).Prime) : m = 3 := by
  have hm3 : 3 ≤ m := by have := hm.two_le; omega
  have hne3 : N - m ≠ 3 := by omega
  have hmod : (N - m) % 3 ≠ 1 := hy _ (by omega) (by omega) hprime
  have hmod0 : (N - m) % 3 ≠ 0 := by
    intro h0
    have h3 : 3 ∣ N - m := Nat.dvd_of_mod_eq_zero h0
    rcases (Nat.Prime.eq_one_or_self_of_dvd hprime 3 h3) with h | h <;> omega
  have hm0 : m % 3 = 0 := by omega
  have h3m : 3 ∣ m := Nat.dvd_of_mod_eq_zero hm0
  rcases (Nat.Prime.eq_one_or_self_of_dvd hm 3 h3m) with h | h <;> omega

/-! ## Proposition 1.4(a): the union bound -/

/-- `#{N ∈ T : N - p prime for some prime p ∈ Q}` is at most `Σ_{p ∈ Q} #{N ∈ T : N - p prime}`. -/
theorem union_bound (T Q : Finset ℕ) :
    (T.filter (fun N => ∃ p ∈ Q, (N - p).Prime)).card ≤
      ∑ p ∈ Q, (T.filter (fun N => (N - p).Prime)).card := by
  classical
  have hsub : T.filter (fun N => ∃ p ∈ Q, (N - p).Prime) ⊆
      Q.biUnion (fun p => T.filter (fun N => (N - p).Prime)) := by
    intro N hN
    obtain ⟨hNT, p, hpQ, hp⟩ := Finset.mem_filter.mp hN
    exact Finset.mem_biUnion.mpr ⟨p, hpQ, Finset.mem_filter.mpr ⟨hNT, hp⟩⟩
  exact (Finset.card_le_card hsub).trans Finset.card_biUnion_le

/-! ## Theorem 1.8(a): Richert's weights force few prime factors -/

/-- The positivity step in the proof of Theorem 1.8(a).  `s` is the set of prime factors of a
squarefree sifted `m`, `t p = log p / log y`, and `Σ t p < μ u` encodes `m < U = D^μ`,
`y = D^{1/u}`.  If the Richert weight `1 - λ Σ_{p ∈ s, t p < 1} (1 - t p)` is positive with
`λ = 1/(r + 1 - μ u) > 0`, then `ν(m) = #s ≤ r`. -/
theorem richert_positivity (s : Finset ℕ) (t : ℕ → ℝ) (μ u : ℝ) (r : ℕ)
    (hsum : ∑ p ∈ s, t p < μ * u) (hlam : 0 < (r : ℝ) + 1 - μ * u)
    (hpos : 0 < 1 - (1 / ((r : ℝ) + 1 - μ * u)) * ∑ p ∈ s.filter (fun p => t p < 1), (1 - t p)) :
    s.card ≤ r := by
  classical
  set c := (r : ℝ) + 1 - μ * u with hc
  -- the restricted sum dominates the full sum, whose terms with `t p ≥ 1` are `≤ 0`
  have hsplit := Finset.sum_filter_add_sum_filter_not s (fun p => t p < 1) (fun p => 1 - t p)
  have hneg : ∑ p ∈ s.filter (fun p => ¬ t p < 1), (1 - t p) ≤ 0 := by
    apply Finset.sum_nonpos
    intro p hp
    have := (Finset.mem_filter.mp hp).2
    linarith [not_lt.mp this]
  have hfull : ∑ p ∈ s, (1 - t p) = (s.card : ℝ) - ∑ p ∈ s, t p := by
    rw [Finset.sum_sub_distrib]; simp
  have hge : (s.card : ℝ) - μ * u < ∑ p ∈ s.filter (fun p => t p < 1), (1 - t p) := by
    linarith
  have hlt : (1 / c) * ∑ p ∈ s.filter (fun p => t p < 1), (1 - t p) < 1 := by linarith
  have hlt' : ∑ p ∈ s.filter (fun p => t p < 1), (1 - t p) < c := by
    have h := hlt
    rw [one_div, inv_mul_lt_iff₀ hlam] at h
    linarith
  have : (s.card : ℝ) < r + 1 := by linarith
  have : (s.card : ℝ) < ((r + 1 : ℕ) : ℝ) := by push_cast; linarith
  exact Nat.lt_succ_iff.mp (by exact_mod_cast this)


/-- The case `λ = 0` (Remark 9.1): if every prime factor of `m ≠ 0` is at least `z ≥ 2` and
`m < z^{r+1}`, then `Ω(m) ≤ r`. -/
theorem sifted_Omega_le (m z r : ℕ) (hm : m ≠ 0) (hz : 2 ≤ z)
    (hf : ∀ p ∈ m.primeFactorsList, z ≤ p) (hlt : m < z ^ (r + 1)) :
    m.primeFactorsList.length ≤ r := by
  have hprod : m.primeFactorsList.prod = m := Nat.prod_primeFactorsList hm
  have hpow : z ^ m.primeFactorsList.length ≤ m := by
    calc z ^ m.primeFactorsList.length ≤ m.primeFactorsList.prod :=
          List.pow_card_le_prod _ _ hf
      _ = m := hprod
  have : z ^ m.primeFactorsList.length < z ^ (r + 1) := lt_of_le_of_lt hpow hlt
  have := (Nat.pow_lt_pow_iff_right (by omega)).mp this
  omega

/-- The value of Richert's bracket at its minimum (proof of Theorem 1.8(a)): with
`c = 3^{1-μ}` and `u = 4/(4-c)`, `μu + G(u)/log 3 = μ + log(4-c)/log 3`, where
`G(u) = u log(4/u) - (u-1) log(3/(u-1))`. -/
theorem richert_min_value (μ : ℝ) (hc : (3 : ℝ) ^ (1 - μ) < 4) :
    let c := (3 : ℝ) ^ (1 - μ)
    let u := 4 / (4 - c)
    μ * u + (u * Real.log (4 / u) - (u - 1) * Real.log (3 / (u - 1))) / Real.log 3
      = μ + Real.log (4 - c) / Real.log 3 := by
  intro c u
  have hc0 : 0 < c := Real.rpow_pos_of_pos (by norm_num) _
  have h4c : 0 < 4 - c := by linarith
  have hl3 : 0 < Real.log 3 := Real.log_pos (by norm_num)
  have hu1 : u - 1 = c / (4 - c) := by
    simp only [u]; field_simp; ring
  have h4u : 4 / u = 4 - c := by
    simp only [u]; field_simp
  have h3u : 3 / (u - 1) = 3 * (4 - c) / c := by
    rw [hu1]; field_simp
  have hlogc : Real.log c = (1 - μ) * Real.log 3 := Real.log_rpow (by norm_num) _
  have hlog3 : Real.log (3 * (4 - c) / c) = Real.log 3 + Real.log (4 - c) - Real.log c := by
    rw [Real.log_div (by positivity) hc0.ne', Real.log_mul (by norm_num) h4c.ne']
  rw [h4u, h3u, hlog3, hlogc]
  have huu : u - (u - 1) = 1 := by ring
  field_simp
  ring

/-! ## Lemma 9.2: Chen-type weights with a cut at `U^β` -/

/-- Lemma 9.2.  `s` is the set of prime factors of a squarefree sifted `m < U`, and
`x p = log p / log U`.  Every factor has `x p ≥ ζ`, and `Σ x p < 1`.  With
`n = #{p ∈ s : x p < β}` the weight is
`W = 1 - n/2 - ½·[n = 1 ∧ #s ∈ {3, 4}] - [n = 0 ∧ #s = 3]`
(the indicator conditions are membership in `𝓜₃^β ∪ 𝓜₄^β` and in `𝓜₃^0`).
If `β > 1/4`, `β > (1 - ζ)/4` and `W > 0`, then `#s ≤ 2`. -/
theorem chen_weight (s : Finset ℕ) (x : ℕ → ℝ) (ζ β : ℝ)
    (hz : ∀ p ∈ s, ζ ≤ x p) (hsum : ∑ p ∈ s, x p < 1)
    (hβ1 : 1 / 4 < β) (hβ2 : (1 - ζ) / 4 < β)
    (hW : 0 < 1 - ((s.filter (fun p => x p < β)).card : ℝ) / 2
        - (if (s.filter (fun p => x p < β)).card = 1 ∧ (s.card = 3 ∨ s.card = 4) then 1 / 2 else 0)
        - (if (s.filter (fun p => x p < β)).card = 0 ∧ s.card = 3 then 1 else 0)) :
    s.card ≤ 2 := by
  classical
  set n := (s.filter (fun p => x p < β)).card with hn
  set L := s.filter (fun p => ¬ x p < β) with hL
  have hcard : n + L.card = s.card :=
    Finset.card_filter_add_card_filter_not (s := s) (fun p => x p < β)
  have hsplit := Finset.sum_filter_add_sum_filter_not s (fun p => x p < β) x
  -- lower bounds for the two parts of the sum
  have hsmall : ζ * n ≤ ∑ p ∈ s.filter (fun p => x p < β), x p := by
    have := Finset.card_nsmul_le_sum (s.filter (fun p => x p < β)) x ζ
      (fun p hp => hz p (Finset.mem_filter.mp hp).1)
    simpa [nsmul_eq_mul, mul_comm] using this
  have hlarge : β * L.card ≤ ∑ p ∈ L, x p := by
    have := Finset.card_nsmul_le_sum L x β
      (fun p hp => not_lt.mp (Finset.mem_filter.mp hp).2)
    simpa [nsmul_eq_mul, mul_comm] using this
  by_contra hcon
  have hcon' : 3 ≤ s.card := by omega
  have hA : (0 : ℝ) ≤ (if n = 1 ∧ (s.card = 3 ∨ s.card = 4) then 1 / 2 else 0) := by
    split_ifs <;> norm_num
  have hB : (0 : ℝ) ≤ (if n = 0 ∧ s.card = 3 then 1 else 0) := by
    split_ifs <;> norm_num
  have hcases : n = 0 ∨ n = 1 ∨ 2 ≤ n := by omega
  rcases hcases with h0 | h1 | hn2
  · -- `n = 0`: all factors are large, so `#s ≤ 3`; `#s = 3` gives `W = 0`.
    have hempty : s.filter (fun p => x p < β) = ∅ := Finset.card_eq_zero.mp (hn.symm.trans h0)
    have hs0 : ∑ p ∈ s.filter (fun p => x p < β), x p = 0 := by rw [hempty]; simp
    have hL3 : β * (L.card : ℝ) < 1 := by linarith
    have hLc : L.card ≤ 3 := by
      by_contra h
      have h' := not_le.mp h
      have : (4 : ℝ) ≤ L.card := by exact_mod_cast h'
      nlinarith
    have hs3 : s.card = 3 := by omega
    rw [if_neg (fun h => absurd h.1 (by omega)), if_pos ⟨h0, hs3⟩] at hW
    have : (n : ℝ) = 0 := by exact_mod_cast h0
    linarith
  · -- `n = 1`: at most three large factors; `#s ∈ {3,4}` gives `W = 0`.
    have hn1 : (n : ℝ) = 1 := by exact_mod_cast h1
    have hpos1 : ζ ≤ ∑ p ∈ s.filter (fun p => x p < β), x p := by
      have := hsmall; rw [hn1] at this; linarith
    have hL3 : β * (L.card : ℝ) < 1 - ζ := by linarith
    have hLc : L.card ≤ 3 := by
      by_contra h
      have h' := not_le.mp h
      have : (4 : ℝ) ≤ L.card := by exact_mod_cast h'
      nlinarith
    have hs34 : s.card = 3 ∨ s.card = 4 := by omega
    rw [if_pos ⟨h1, hs34⟩, if_neg (fun h => absurd h.1 (by omega))] at hW
    linarith
  · -- `n ≥ 2`: `W ≤ 0`.
    have : (2 : ℝ) ≤ n := by exact_mod_cast hn2
    linarith

/-! ## Corollary 1.7: assembling the explicit statement -/

/-- The constant `10^{7.5}`. -/
noncomputable def C75 : ℝ := (10 : ℝ) ^ (15 / 2 : ℝ)

lemma C75_ge : (100 : ℝ) ≤ C75 := by
  unfold C75
  have h : (10 : ℝ) ^ (2 : ℝ) ≤ (10 : ℝ) ^ (15 / 2 : ℝ) :=
    Real.rpow_le_rpow_of_exponent_le (by norm_num) (by norm_num)
  have h2 : (10 : ℝ) ^ (2 : ℝ) = 100 := by norm_num
  linarith

lemma exp_three_halves_lt_seven : Real.exp (3 / 2) < 7 := by
  have he : Real.exp 1 < 2.7182818286 := Real.exp_one_lt_d9
  have h3 : Real.exp (3 / 2) ^ 2 = Real.exp 1 ^ 3 := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]; norm_num
  have hpos : 0 < Real.exp 1 := Real.exp_pos 1
  have h27 : Real.exp 1 ^ 3 < 49 := by
    have : Real.exp 1 ^ 3 < 2.7182818286 ^ 3 := by gcongr
    linarith [show (2.7182818286 : ℝ) ^ 3 < 49 by norm_num]
  nlinarith [Real.exp_pos (3 / 2)]

lemma log_seven_gt : (3 / 2 : ℝ) < Real.log 7 := by
  rw [Real.lt_log_iff_exp_lt (by norm_num)]
  exact exp_three_halves_lt_seven

/-- For `N ≥ 7`, `(log N · log log N)^4 ≥ 1/16`. -/
lemma loglog_lower (N : ℝ) (hN : 7 ≤ N) :
    (1 / 16 : ℝ) ≤ (Real.log N * Real.log (Real.log N)) ^ 4 := by
  have hlog : (3 / 2 : ℝ) < Real.log N :=
    lt_of_lt_of_le log_seven_gt (Real.log_le_log (by norm_num) hN)
  have hll : (1 / 3 : ℝ) ≤ Real.log (Real.log N) := by
    have h1 := Real.one_sub_inv_le_log_of_pos (show 0 < Real.log N by linarith)
    have h2 : (Real.log N)⁻¹ ≤ 2 / 3 := by
      rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
    linarith
  have hprod : (1 / 2 : ℝ) ≤ Real.log N * Real.log (Real.log N) := by nlinarith
  have : ((1 / 2 : ℝ)) ^ 4 ≤ (Real.log N * Real.log (Real.log N)) ^ 4 := by
    apply pow_le_pow_left₀ (by norm_num) hprod
  norm_num at this ⊢
  linarith

lemma exp_41614_le : Real.exp 41.614 ≤ 4 * 10 ^ 18 := by
  have he : Real.exp 1 < 2.7182818286 := Real.exp_one_lt_d9
  have h1 : Real.exp 41.614 ≤ Real.exp 42 := Real.exp_le_exp.mpr (by norm_num)
  have h2 : Real.exp 42 = Real.exp 1 ^ 42 := by
    rw [← Real.exp_nat_mul]; norm_num
  have h3 : Real.exp 1 ^ 42 ≤ (2.7182818286 : ℝ) ^ 42 := by
    gcongr
  have h4 : (2.7182818286 : ℝ) ^ 42 ≤ 4 * 10 ^ 18 := by norm_num
  linarith

/-- Corollary 1.7 from its two inputs.  `hBin`: binary Goldbach for even `4 ≤ n ≤ 4·10^18`
(Oliveira e Silva–Herzog–Pardi).  `hT4E`: Theorem 1.6 (which assumes GRH and rests on the
computer-assisted Proposition 7.6).  Conclusion: every odd `N ≥ 7` is `p₁ + p₂ + p₃` with
`p₃ ≤ 10^{7.5} (log N log log N)^4`. -/
theorem explicit_corollary
    (hBin : ∀ n : ℕ, Even n → 4 ≤ n → n ≤ 4 * 10 ^ 18 →
      ∃ p q : ℕ, p.Prime ∧ q.Prime ∧ n = p + q)
    (hT4E : ∀ N : ℕ, Odd N → Real.exp 41.614 ≤ (N : ℝ) →
      ∃ p₁ p₂ p₃ : ℕ, p₁.Prime ∧ p₂.Prime ∧ p₃.Prime ∧ N = p₁ + p₂ + p₃ ∧
        (p₃ : ℝ) ≤ C75 * (Real.log N * Real.log (Real.log N)) ^ 4) :
    ∀ N : ℕ, Odd N → 7 ≤ N →
      ∃ p₁ p₂ p₃ : ℕ, p₁.Prime ∧ p₂.Prime ∧ p₃.Prime ∧ N = p₁ + p₂ + p₃ ∧
        (p₃ : ℝ) ≤ C75 * (Real.log N * Real.log (Real.log N)) ^ 4 := by
  intro N hodd h7
  by_cases hbig : Real.exp 41.614 ≤ (N : ℝ)
  · exact hT4E N hodd hbig
  · have hbig := not_le.mp hbig
    have hNle : (N : ℝ) ≤ 4 * 10 ^ 18 := le_of_lt (lt_of_lt_of_le hbig exp_41614_le)
    have hNle' : N ≤ 4 * 10 ^ 18 := by exact_mod_cast hNle
    have heven : Even (N - 3) := by
      rcases hodd with ⟨k, hk⟩
      exact ⟨k - 1, by omega⟩
    obtain ⟨p, q, hp, hq, hpq⟩ := hBin (N - 3) heven (by omega) (by omega)
    refine ⟨p, q, 3, hp, hq, Nat.prime_three, by omega, ?_⟩
    have hN7 : (7 : ℝ) ≤ N := by exact_mod_cast h7
    have hl := loglog_lower N hN7
    have hC := C75_ge
    push_cast
    nlinarith

end GoldbachSmall

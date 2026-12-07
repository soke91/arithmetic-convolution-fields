import LiouvilleCK.Basic

/-!
# Levels at powers of two (Section 7.1)

For `f : ℕ → ℤ` and `k ≥ 1`,
`U_k(f) = Σ_{n < 2^k, n odd} f(n) f(2^k - n)`, `u_k = U_k / 2^{k-1}` and `D_k = 1 - |u_k|`.
This file formalizes the elementary steps of Section 7.1: the recursion
`R_f(2^k) = R_f(2^{k-1}) + U_k(f)`, the size of the odd bad sets, the identity and the counting
inequality of the lemma linking three consecutive levels, the window arguments that turn the
level-sign dichotomy into the window bounds (the dichotomy itself, which rests on the variance
bound of Klurman–Mangerel–Teräväinen, is a hypothesis), the bound for `R(2^k)` from the window
bound, the arithmetic of the real-character case, and the construction of the remark on levels.
-/

namespace LiouvilleCK

open Finset

variable {f : ℕ → ℤ}

/-- The odd `n` with `0 < n < 2^k`. -/
def oddBelow (k : ℕ) : Finset ℕ := (range (2 ^ k)).filter (fun n => n % 2 = 1)

/-- `U_k(f) = Σ_{n < 2^k odd} f(n) f(2^k - n)`, the contribution of the odd `n` to `R_f(2^k)`. -/
def U (f : ℕ → ℤ) (k : ℕ) : ℤ := ∑ n ∈ oddBelow k, f n * f (2 ^ k - n)

/-- `u_k(f) = U_k(f) / 2^{k-1}`. -/
noncomputable def u (f : ℕ → ℤ) (k : ℕ) : ℝ := (U f k : ℝ) / 2 ^ (k - 1)

/-- `D_k(f) = 1 - |u_k(f)|`. -/
noncomputable def D (f : ℕ → ℤ) (k : ℕ) : ℝ := 1 - |u f k|

/-- The odd bad set `B*_{2^k}(ε) = {n < 2^k odd : f(n) f(2^k - n) ≠ ε}`. -/
def badOdd (f : ℕ → ℤ) (k : ℕ) (ε : ℤ) : Finset ℕ :=
  (oddBelow k).filter (fun n => f n * f (2 ^ k - n) ≠ ε)

lemma mem_oddBelow {k n : ℕ} : n ∈ oddBelow k ↔ n < 2 ^ k ∧ n % 2 = 1 := by
  simp [oddBelow]

lemma mem_badOdd {k n : ℕ} {ε : ℤ} :
    n ∈ badOdd f k ε ↔ (n < 2 ^ k ∧ n % 2 = 1) ∧ f n * f (2 ^ k - n) ≠ ε := by
  simp [badOdd, oddBelow]

/-! ## The recursion `R_f(2^k) = R_f(2^{k-1}) + U_k(f)` -/

/-- Equation (9) (proof of Corollary 7.4): splitting `R_f(2^{k+1})` into odd and even `n`, and using
`f(2n) f(2^{k+1} - 2n) = f(2)^2 f(n) f(2^k - n)`. -/
theorem R_rec (hf : IsCMSign f) (k : ℕ) : R f (2 ^ (k + 1)) = R f (2 ^ k) + U f (k + 1) := by
  have hP : (2 : ℕ) ^ (k + 1) = 2 * 2 ^ k := by ring
  unfold R U oddBelow
  rw [hP]
  generalize 2 ^ k = P
  rw [← Finset.sum_filter_add_sum_filter_not (Ioo 0 (2 * P)) (fun n => n % 2 = 1), add_comm]
  congr 1
  · apply Finset.sum_nbij' (fun n => n / 2) (fun m => 2 * m)
    · intro a ha; simp only [Finset.mem_filter, Finset.mem_Ioo] at ha ⊢; omega
    · intro a ha; simp only [Finset.mem_filter, Finset.mem_Ioo] at ha ⊢; omega
    · intro a ha; simp only [Finset.mem_filter, Finset.mem_Ioo] at ha; omega
    · intro a ha; simp only [Finset.mem_Ioo] at ha; omega
    · intro a ha
      simp only [Finset.mem_filter, Finset.mem_Ioo] at ha
      obtain ⟨m, rfl⟩ : ∃ m, a = 2 * m := ⟨a / 2, by omega⟩
      have h3 : 2 * P - 2 * m = 2 * (P - m) := by omega
      have hm : 2 * m / 2 = m := by omega
      rw [h3, hm, hf.mul, hf.mul]
      have := hf.sq_eq_one (show 0 < 2 by norm_num)
      linear_combination (f m * f (P - m)) * this
  · apply Finset.sum_congr _ (fun _ _ => rfl)
    ext n; simp only [Finset.mem_filter, Finset.mem_Ioo, Finset.mem_range]; omega

/-- Iterating the recursion: `R_f(2^k) = Σ_{1 ≤ i ≤ k} U_i(f)`, since `R_f(1) = 0`. -/
theorem R_two_pow (hf : IsCMSign f) (k : ℕ) : R f (2 ^ k) = ∑ i ∈ range k, U f (i + 1) := by
  induction k with
  | zero =>
    have : Ioo 0 1 = (∅ : Finset ℕ) := by ext n; simp; omega
    simp [R, this]
  | succ k ih => rw [R_rec hf k, ih, Finset.sum_range_succ]

/-! ## The size of the odd bad sets -/

lemma card_odd_range (P : ℕ) : ((range (2 * P)).filter (fun n => n % 2 = 1)).card = P := by
  have : (range (2 * P)).filter (fun n => n % 2 = 1) = (range P).image (fun t => 2 * t + 1) := by
    ext n
    simp only [Finset.mem_filter, Finset.mem_range, Finset.mem_image]
    constructor
    · rintro ⟨h1, h2⟩; exact ⟨n / 2, by omega, by omega⟩
    · rintro ⟨t, ht, rfl⟩; omega
  rw [this, Finset.card_image_of_injective _ (fun a b h => by omega),
    Finset.card_range]

lemma card_oddBelow (j : ℕ) : (oddBelow (j + 1)).card = 2 ^ j := by
  have hP : (2 : ℕ) ^ (j + 1) = 2 * 2 ^ j := by ring
  unfold oddBelow
  rw [hP, card_odd_range]

lemma oddBelow_term (hf : IsCMSign f) {k n : ℕ} (hn : n ∈ oddBelow k) :
    f n * f (2 ^ k - n) = 1 ∨ f n * f (2 ^ k - n) = -1 := by
  rw [mem_oddBelow] at hn
  rcases hf.sign n (by omega) with h1 | h1 <;>
  rcases hf.sign (2 ^ k - n) (by omega) with h2 | h2 <;> simp [h1, h2]

/-- The analogue of Lemma 2.1 for the odd terms: `U_k(f) = ε (#odd - 2 |B*_{2^k}(ε)|)`. -/
theorem U_eq (hf : IsCMSign f) (k : ℕ) (ε : ℤ) (hε : ε = 1 ∨ ε = -1) :
    U f k = ε * (((oddBelow k).card : ℤ) - 2 * (badOdd f k ε).card) := by
  classical
  unfold U badOdd
  rw [← Finset.sum_filter_add_sum_filter_not (oddBelow k) (fun n => f n * f (2 ^ k - n) ≠ ε)]
  have hbad : ∀ n ∈ (oddBelow k).filter (fun n => f n * f (2 ^ k - n) ≠ ε),
      f n * f (2 ^ k - n) = -ε := by
    intro n hn
    rw [Finset.mem_filter] at hn
    rcases oddBelow_term hf hn.1 with h | h <;> rcases hε with e | e <;> simp_all
  have hgood : ∀ n ∈ (oddBelow k).filter (fun n => ¬ f n * f (2 ^ k - n) ≠ ε),
      f n * f (2 ^ k - n) = ε := by
    intro n hn
    rw [Finset.mem_filter] at hn
    simpa using hn.2
  rw [Finset.sum_congr rfl hbad, Finset.sum_congr rfl hgood]
  simp only [Finset.sum_const, nsmul_eq_mul]
  have hcard := Finset.card_filter_add_card_filter_not
    (s := oddBelow k) (fun n => f n * f (2 ^ k - n) ≠ ε)
  have : (((oddBelow k).filter (fun n => ¬ f n * f (2 ^ k - n) ≠ ε)).card : ℤ)
      = ((oddBelow k).card : ℤ) - ((oddBelow k).filter
          (fun n => f n * f (2 ^ k - n) ≠ ε)).card := by
    rw [← hcard]; push_cast; ring
  rw [this]; ring

/-- Equation (8), in the form `2 |B*_{2^{j+1}}(ε)| = 2^j (1 - ε u_{j+1})`. -/
theorem card_badOdd (hf : IsCMSign f) (j : ℕ) (ε : ℤ) (hε : ε = 1 ∨ ε = -1) :
    2 * ((badOdd f (j + 1) ε).card : ℝ) = 2 ^ j * (1 - ε * u f (j + 1)) := by
  have hU := U_eq hf (j + 1) ε hε
  rw [card_oddBelow] at hU
  have hU' : (U f (j + 1) : ℝ) = ε * (2 ^ j - 2 * ((badOdd f (j + 1) ε).card : ℝ)) := by
    exact_mod_cast hU
  unfold u
  simp only [Nat.add_sub_cancel]
  rw [hU']
  have h2 : (0 : ℝ) < 2 ^ j := by positivity
  field_simp
  rcases hε with rfl | rfl <;> push_cast <;> ring

/-- `|u_k(f)| ≤ 1`, so `0 ≤ D_k(f) ≤ 1`. -/
theorem abs_u_le_one (hf : IsCMSign f) (k : ℕ) (hk : 1 ≤ k) : |u f k| ≤ 1 := by
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  have h1 := card_badOdd hf j 1 (Or.inl rfl)
  have h2 := card_badOdd hf j (-1) (Or.inr rfl)
  have hp : (0 : ℝ) < 2 ^ j := by positivity
  have c1 : (0 : ℝ) ≤ (badOdd f (j + 1) 1).card := by positivity
  have c2 : (0 : ℝ) ≤ (badOdd f (j + 1) (-1)).card := by positivity
  push_cast at h1 h2
  rw [abs_le]
  constructor <;> nlinarith

theorem D_nonneg (hf : IsCMSign f) (k : ℕ) (hk : 1 ≤ k) : 0 ≤ D f k := by
  unfold D; linarith [abs_u_le_one hf k hk]

/-! ## Halves of the odd bad sets -/

/-- The odd bad set at level `k ≥ 2` is invariant under `n ↦ 2^k - n`, which has no odd fixed
point; so each half `[1, 2^{k-1})`, `(2^{k-1}, 2^k)` holds half of it. Stated with `H = 2^{k-1}`. -/
theorem badOdd_half (k H : ℕ) (hk : 2 ^ k = 2 * H) (hH : H % 2 = 0) (ε : ℤ) :
    2 * ((badOdd f k ε).filter (· < H)).card = (badOdd f k ε).card ∧
    2 * ((badOdd f k ε).filter (H < ·)).card = (badOdd f k ε).card := by
  have hsym : ((badOdd f k ε).filter (· < H)).card = ((badOdd f k ε).filter (H < ·)).card := by
    apply Finset.card_nbij' (fun n => 2 ^ k - n) (fun n => 2 ^ k - n)
    · intro a ha
      simp only [Finset.mem_coe, Finset.mem_filter, mem_badOdd] at ha ⊢
      have e : 2 ^ k - (2 ^ k - a) = a := by omega
      rw [e, mul_comm]
      exact ⟨⟨⟨by omega, by omega⟩, ha.1.2⟩, by omega⟩
    · intro a ha
      simp only [Finset.mem_coe, Finset.mem_filter, mem_badOdd] at ha ⊢
      have e : 2 ^ k - (2 ^ k - a) = a := by omega
      rw [e, mul_comm]
      exact ⟨⟨⟨by omega, by omega⟩, ha.1.2⟩, by omega⟩
    · intro a ha
      simp only [Finset.mem_coe, Finset.mem_filter, mem_badOdd] at ha
      dsimp only; omega
    · intro a ha
      simp only [Finset.mem_coe, Finset.mem_filter, mem_badOdd] at ha
      dsimp only; omega
  have hsplit := Finset.card_filter_add_card_filter_not (s := badOdd f k ε) (· < H)
  have hfil : (badOdd f k ε).filter (fun n => ¬ n < H) = (badOdd f k ε).filter (H < ·) := by
    apply Finset.filter_congr
    intro x hx
    rw [mem_badOdd] at hx
    omega
  rw [hfil] at hsplit
  omega

/-! ## Lemma 7.7: three consecutive levels -/

/-- Lemma 7.7, the identity, with `P = 2^i`: the four brackets
`[f(m) f(P-m)] [f(3m) f(P-3m)] [f(P+m) f(2P-(P+m))] [f(3P+3m) f(4P-(3P+3m))]`
(terms of `U_i, U_i, U_{i+1}, U_{i+2}`) have product `1`. Only `f(3)^2 = 1` is used. -/
theorem three_levels_identity (hf : IsCMSign f) {P m : ℕ} (hm : 0 < m) (h3m : 3 * m < P) :
    (f m * f (P - m)) * (f (3 * m) * f (P - 3 * m)) *
      (f (P + m) * f (2 * P - (P + m))) *
      (f (3 * P + 3 * m) * f (4 * P - (3 * P + 3 * m))) = 1 := by
  have e1 : 2 * P - (P + m) = P - m := by omega
  have e2 : 4 * P - (3 * P + 3 * m) = P - 3 * m := by omega
  have e3 : 3 * P + 3 * m = 3 * (P + m) := by ring
  rw [e1, e2, e3, hf.mul 3 m, hf.mul 3 (P + m)]
  have s3 := hf.sq_eq_one (show 0 < 3 by norm_num)
  have sm := hf.sq_eq_one hm
  have s1 := hf.sq_eq_one (show 0 < P - m by omega)
  have s2 := hf.sq_eq_one (show 0 < P - 3 * m by omega)
  have s4 := hf.sq_eq_one (show 0 < P + m by omega)
  calc f m * f (P - m) * (f 3 * f m * f (P - 3 * m)) * (f (P + m) * f (P - m)) *
        (f 3 * f (P + m) * f (P - 3 * m))
      = (f 3 * f 3) * (f m * f m) * (f (P - m) * f (P - m)) * (f (P - 3 * m) * f (P - 3 * m)) *
        (f (P + m) * f (P + m)) := by ring
    _ = 1 := by rw [s3, sm, s1, s2, s4]; norm_num

lemma term_of_not_badOdd {k n : ℕ} {ε : ℤ} (hn : n < 2 ^ k ∧ n % 2 = 1)
    (h : n ∉ badOdd f k ε) : f n * f (2 ^ k - n) = ε := by
  by_contra hne
  exact h (mem_badOdd.2 ⟨hn, hne⟩)

/-- At least `(2^i + 2)/6` odd `m` have `3m < 2^i`. -/
lemma card_three_lower (i : ℕ) :
    (2 ^ i + 2) / 6 ≤ ((oddBelow i).filter (fun m => 3 * m < 2 ^ i)).card := by
  have hsub : (range ((2 ^ i + 2) / 6)).image (fun t => 2 * t + 1)
      ⊆ (oddBelow i).filter (fun m => 3 * m < 2 ^ i) := by
    intro n hn
    simp only [Finset.mem_image, Finset.mem_range] at hn
    obtain ⟨t, ht, rfl⟩ := hn
    simp only [Finset.mem_filter, mem_oddBelow]
    omega
  calc (2 ^ i + 2) / 6 = ((range ((2 ^ i + 2) / 6)).image (fun t => 2 * t + 1)).card := by
        rw [Finset.card_image_of_injective _ (fun a b h => by omega), Finset.card_range]
    _ ≤ _ := Finset.card_le_card hsub

/-- Lemma 7.7, the counting step at `i = j + 2`: if `e₁ e₂ = -1`, every odd `m` with
`3m < 2^i` lies in one of four sets, of sizes at most `|B*_{2^i}(e₀)|/2`, `|B*_{2^i}(e₀)|`,
`|B*_{2^{i+1}}(e₁)|/2`, `|B*_{2^{i+2}}(e₂)|/2` (lower half, whole set, upper halves). -/
theorem three_levels_count (hf : IsCMSign f) (j : ℕ) (e0 e1 e2 : ℤ) (h0 : e0 = 1 ∨ e0 = -1)
    (h12 : e1 * e2 = -1) :
    ((oddBelow (j + 2)).filter (fun m => 3 * m < 2 ^ (j + 2))).card ≤
      ((badOdd f (j + 2) e0).filter (· < 2 ^ (j + 1))).card + (badOdd f (j + 2) e0).card +
      ((badOdd f (j + 3) e1).filter (2 ^ (j + 2) < ·)).card +
      ((badOdd f (j + 4) e2).filter (2 ^ (j + 3) < ·)).card := by
  set O := (oddBelow (j + 2)).filter (fun m => 3 * m < 2 ^ (j + 2)) with hO
  have hP1 : (2 : ℕ) ^ (j + 1) = 2 * 2 ^ j := by ring
  have hP2 : (2 : ℕ) ^ (j + 2) = 4 * 2 ^ j := by ring
  have hP3 : (2 : ℕ) ^ (j + 3) = 8 * 2 ^ j := by ring
  have hP4 : (2 : ℕ) ^ (j + 4) = 16 * 2 ^ j := by ring
  have cover : O ⊆ O.filter (fun m => m ∈ badOdd f (j + 2) e0) ∪
      O.filter (fun m => 3 * m ∈ badOdd f (j + 2) e0) ∪
      O.filter (fun m => 2 ^ (j + 2) + m ∈ badOdd f (j + 3) e1) ∪
      O.filter (fun m => 3 * 2 ^ (j + 2) + 3 * m ∈ badOdd f (j + 4) e2) := by
    intro m hm
    have hm' := hm
    simp only [hO, Finset.mem_filter, mem_oddBelow] at hm'
    by_contra hc
    simp only [Finset.mem_union, Finset.mem_filter, not_or, not_and] at hc
    obtain ⟨⟨⟨c1, c2⟩, c3⟩, c4⟩ := hc
    have t1 := term_of_not_badOdd (f := f) (k := j + 2) ⟨by omega, by omega⟩ (c1 hm)
    have t2 := term_of_not_badOdd (f := f) (k := j + 2) ⟨by omega, by omega⟩ (c2 hm)
    have t3 := term_of_not_badOdd (f := f) (k := j + 3) ⟨by omega, by omega⟩ (c3 hm)
    have t4 := term_of_not_badOdd (f := f) (k := j + 4) ⟨by omega, by omega⟩ (c4 hm)
    have hid := three_levels_identity hf (P := 2 ^ (j + 2)) (m := m) (by omega) hm'.2
    rw [show (2 : ℕ) ^ (j + 3) = 2 * 2 ^ (j + 2) by ring] at t3
    rw [show (2 : ℕ) ^ (j + 4) = 4 * 2 ^ (j + 2) by ring] at t4
    rw [t1, t2, t3, t4] at hid
    have he0 : e0 * e0 = 1 := by rcases h0 with rfl | rfl <;> norm_num
    have : e0 * e0 * e1 * e2 = -1 := by rw [he0, one_mul, h12]
    linarith
  calc O.card ≤ (O.filter (fun m => m ∈ badOdd f (j + 2) e0)).card +
        (O.filter (fun m => 3 * m ∈ badOdd f (j + 2) e0)).card +
        (O.filter (fun m => 2 ^ (j + 2) + m ∈ badOdd f (j + 3) e1)).card +
        (O.filter (fun m => 3 * 2 ^ (j + 2) + 3 * m ∈ badOdd f (j + 4) e2)).card := by
        refine (Finset.card_le_card cover).trans ?_
        refine (Finset.card_union_le _ _).trans ?_
        refine Nat.add_le_add_right ((Finset.card_union_le _ _).trans ?_) _
        exact Nat.add_le_add_right (Finset.card_union_le _ _) _
    _ ≤ _ := by
        refine add_le_add (add_le_add (add_le_add ?_ ?_) ?_) ?_
        · apply Finset.card_le_card_of_injOn (fun m => m)
          · intro a ha
            simp only [hO, Finset.mem_coe, Finset.mem_filter, mem_oddBelow, mem_badOdd] at ha ⊢
            exact ⟨ha.2, by omega⟩
          · intro a _ b _ hab; exact hab
        · apply Finset.card_le_card_of_injOn (fun m => 3 * m)
          · intro a ha
            simp only [hO, Finset.mem_coe, Finset.mem_filter] at ha ⊢
            exact ha.2
          · intro a _ b _ hab; simp only at hab; omega
        · apply Finset.card_le_card_of_injOn (fun m => 2 ^ (j + 2) + m)
          · intro a ha
            simp only [hO, Finset.mem_coe, Finset.mem_filter, mem_oddBelow] at ha ⊢
            exact ⟨ha.2, by omega⟩
          · intro a _ b _ hab; simp only at hab; omega
        · apply Finset.card_le_card_of_injOn (fun m => 3 * 2 ^ (j + 2) + 3 * m)
          · intro a ha
            simp only [hO, Finset.mem_coe, Finset.mem_filter, mem_oddBelow] at ha ⊢
            exact ⟨ha.2, by omega⟩
          · intro a _ b _ hab; simp only at hab; omega

/-- Lemma 7.7, the inequality, for any signs `e₀, e₁, e₂` with `e₁ e₂ = -1`:
`9 (1 - e₀ u_i) + 6 (1 - e₁ u_{i+1}) + 12 (1 - e₂ u_{i+2}) ≥ 4 - 12 · 2^{-i}` for `i ≥ 2`. -/
theorem three_levels (hf : IsCMSign f) (i : ℕ) (hi : 2 ≤ i) (e0 e1 e2 : ℤ)
    (h0 : e0 = 1 ∨ e0 = -1) (h1 : e1 = 1 ∨ e1 = -1) (h2 : e2 = 1 ∨ e2 = -1)
    (h12 : e1 * e2 = -1) :
    4 - 12 / (2 : ℝ) ^ i ≤
      9 * (1 - e0 * u f i) + 6 * (1 - e1 * u f (i + 1)) + 12 * (1 - e2 * u f (i + 2)) := by
  obtain ⟨j, rfl⟩ : ∃ j, i = j + 2 := ⟨i - 2, by omega⟩
  have hc := three_levels_count hf j e0 e1 e2 h0 h12
  have hK := card_three_lower (j + 2)
  have hKn : 2 ^ (j + 2) ≤ 6 * ((2 ^ (j + 2) + 2) / 6) + 3 := by omega
  have hb0 := card_badOdd hf (j + 1) e0 h0
  have hb1 := card_badOdd hf (j + 2) e1 h1
  have hb2 := card_badOdd hf (j + 3) e2 h2
  have hh0 := (badOdd_half (f := f) (j + 2) (2 ^ (j + 1)) (by ring)
    (by rw [pow_succ]; omega) e0).1
  have hh1 := (badOdd_half (f := f) (j + 3) (2 ^ (j + 2)) (by ring)
    (by rw [pow_succ]; omega) e1).2
  have hh2 := (badOdd_half (f := f) (j + 4) (2 ^ (j + 3)) (by ring)
    (by rw [pow_succ]; omega) e2).2
  simp only [show j + 1 + 1 = j + 2 from rfl, show j + 2 + 1 = j + 3 from rfl,
    show j + 3 + 1 = j + 4 from rfl] at hb0 hb1 hb2
  set a := 1 - (e0 : ℝ) * u f (j + 2)
  set b := 1 - (e1 : ℝ) * u f (j + 3)
  set c := 1 - (e2 : ℝ) * u f (j + 4)
  set T : ℝ := 2 ^ j with hT
  have hTpos : 0 < T := by positivity
  have p1 : (2 : ℝ) ^ (j + 1) = 2 * T := by rw [hT]; ring
  have p2 : (2 : ℝ) ^ (j + 2) = 4 * T := by rw [hT]; ring
  have p3 : (2 : ℝ) ^ (j + 3) = 8 * T := by rw [hT]; ring
  rw [p1] at hb0
  rw [p2] at hb1
  rw [p3] at hb2
  have hKr : (2 : ℝ) ^ (j + 2) ≤ 6 * (((2 ^ (j + 2) + 2) / 6 : ℕ) : ℝ) + 3 := by
    exact_mod_cast hKn
  rw [p2] at hKr
  have hcr : ((((2 ^ (j + 2) + 2) / 6 : ℕ)) : ℝ) ≤
      (((badOdd f (j + 2) e0).filter (· < 2 ^ (j + 1))).card : ℝ) + (badOdd f (j + 2) e0).card +
      ((badOdd f (j + 3) e1).filter (2 ^ (j + 2) < ·)).card +
      ((badOdd f (j + 4) e2).filter (2 ^ (j + 3) < ·)).card := by
    exact_mod_cast hK.trans hc
  have hh0r : 2 * (((badOdd f (j + 2) e0).filter (· < 2 ^ (j + 1))).card : ℝ)
      = (badOdd f (j + 2) e0).card := by exact_mod_cast hh0
  have hh1r : 2 * (((badOdd f (j + 3) e1).filter (2 ^ (j + 2) < ·)).card : ℝ)
      = (badOdd f (j + 3) e1).card := by exact_mod_cast hh1
  have hh2r : 2 * (((badOdd f (j + 4) e2).filter (2 ^ (j + 3) < ·)).card : ℝ)
      = (badOdd f (j + 4) e2).card := by exact_mod_cast hh2
  have key : 4 * T - 3 ≤ T * (9 * a + 6 * b + 12 * c) := by nlinarith
  rw [p2]
  have e : 4 - 12 / (4 * T) = (4 * T - 3) / T := by field_simp; ring
  rw [e, div_le_iff₀ hTpos]
  linarith

/-- The sign `ε` with `ε x = |x|` (`ε = 1` if `x = 0`). -/
noncomputable def signOf (x : ℝ) : ℤ := if 0 ≤ x then 1 else -1

lemma signOf_pm (x : ℝ) : signOf x = 1 ∨ signOf x = -1 := by
  unfold signOf; split_ifs <;> simp

lemma signOf_mul (x : ℝ) : (signOf x : ℝ) * x = |x| := by
  unfold signOf
  split_ifs with h
  · simp [abs_of_nonneg h]
  · push_cast; rw [abs_of_neg (by linarith)]; ring

/-- Lemma 7.7 as stated: if `u_{i+1} u_{i+2} < 0` and `i ≥ 2`, then
`9 D_i + 6 D_{i+1} + 12 D_{i+2} ≥ 4 - 12 · 2^{-i}`. -/
theorem three_levels_D (hf : IsCMSign f) (i : ℕ) (hi : 2 ≤ i)
    (hu : u f (i + 1) * u f (i + 2) < 0) :
    4 - 12 / (2 : ℝ) ^ i ≤ 9 * D f i + 6 * D f (i + 1) + 12 * D f (i + 2) := by
  have h12 : signOf (u f (i + 1)) * signOf (u f (i + 2)) = -1 := by
    unfold signOf
    split_ifs with ha hb hb
    · nlinarith
    · norm_num
    · norm_num
    · push Not at ha hb; nlinarith
  have := three_levels hf i hi (signOf (u f i)) (signOf (u f (i + 1))) (signOf (u f (i + 2)))
    (signOf_pm _) (signOf_pm _) (signOf_pm _) h12
  simp only [signOf_mul] at this
  simpa [D] using this

/-! ## The window arguments of Theorem 7.3 and Corollary 7.4(i) -/

/-- The window argument. Let `b ≥ 2` and `θ ≤ 1/3 - 2^{-b}`. Either the window sum
`W = Σ_{b ≤ i ≤ b+J+1} D_i` is at least `θ`, or `u_{b+1}, …, u_{b+J+1}` have a common sign `ε`
and then `Σ_{b < i ≤ b+J+1} (1 - ε u_i) ≤ W`. A change of sign `u_{i+1} u_{i+2} < 0` inside the
window is excluded by Lemma 7.7 (`three_levels_D`). -/
theorem window_dichotomy (hf : IsCMSign f) (b J : ℕ) (hb : 2 ≤ b) (θ : ℝ)
    (hθ : θ ≤ 1 / 3 - 1 / 2 ^ b) :
    θ ≤ ∑ t ∈ range (J + 2), D f (b + t) ∨
      ∃ ε : ℤ, (ε = 1 ∨ ε = -1) ∧
        ∑ t ∈ range (J + 1), (1 - ε * u f (b + 1 + t)) ≤ ∑ t ∈ range (J + 2), D f (b + t) := by
  set W := ∑ t ∈ range (J + 2), D f (b + t) with hW
  by_cases hθW : θ ≤ W
  · exact Or.inl hθW
  right
  have hWθ : W < θ := lt_of_not_ge hθW
  have hDnn : ∀ t, 0 ≤ D f (b + t) := fun t => D_nonneg hf _ (by omega)
  have hpos : (0 : ℝ) < 1 / 2 ^ b := by positivity
  -- no level of the window has `u = 0`, since then `D = 1 > W`
  have hne : ∀ t < J + 2, u f (b + t) ≠ 0 := by
    intro t ht h0
    have h1 : D f (b + t) ≤ W :=
      Finset.single_le_sum (f := fun t => D f (b + t)) (fun t _ => hDnn t) (Finset.mem_range.2 ht)
    simp only [D, h0, abs_zero, sub_zero] at h1
    linarith
  -- no change of sign inside the window
  have hnc : ∀ t < J, 0 ≤ u f (b + t + 1) * u f (b + t + 2) := by
    intro t ht
    by_contra hc
    have h3 := three_levels_D hf (b + t) (by omega) (lt_of_not_ge hc)
    have hpow : (1 : ℝ) / 2 ^ (b + t) ≤ 1 / 2 ^ b := by
      apply one_div_le_one_div_of_le (by positivity)
      exact pow_le_pow_right₀ (by norm_num) (by omega)
    have hsub : ∑ s ∈ range (t + 3), D f (b + s) ≤ W := by
      apply Finset.sum_le_sum_of_subset_of_nonneg
      · intro x hx; simp only [Finset.mem_range] at hx ⊢; omega
      · intro x _ _; exact hDnn x
    rw [Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_succ] at hsub
    have hrest : 0 ≤ ∑ s ∈ range t, D f (b + s) := Finset.sum_nonneg (fun x _ => hDnn x)
    have e1 : b + (t + 1) = b + t + 1 := by omega
    have e2 : b + (t + 2) = b + t + 2 := by omega
    rw [e1, e2] at hsub
    have d0 := hDnn t
    have d1 := hDnn (t + 1)
    have d2 := hDnn (t + 2)
    rw [e1] at d1
    rw [e2] at d2
    have : 12 / (2 : ℝ) ^ (b + t) ≤ 12 * (1 / 2 ^ b) := by
      rw [div_eq_mul_one_div]
      exact mul_le_mul_of_nonneg_left hpow (by norm_num)
    linarith
  -- the common sign
  set ε : ℤ := if 0 < u f (b + 1) then 1 else -1 with hεdef
  have hε : ε = 1 ∨ ε = -1 := by rw [hεdef]; split_ifs <;> simp
  have hεsq : (ε : ℝ) * ε = 1 := by rcases hε with h | h <;> rw [h] <;> norm_num
  have hpos' : ∀ t ≤ J, 0 < (ε : ℝ) * u f (b + 1 + t) := by
    intro t ht
    induction t with
    | zero =>
      have h0 := hne 1 (by omega)
      simp only [add_zero]
      rw [hεdef]
      split_ifs with h
      · push_cast; linarith
      · push_cast
        have : u f (b + 1) < 0 := lt_of_le_of_ne (not_lt.1 h) h0
        linarith
    | succ t ih =>
      have ih' := ih (by omega)
      have hn := hnc t (by omega)
      have hz := hne (t + 2) (by omega)
      have e1 : b + 1 + t = b + t + 1 := by omega
      have e2 : b + 1 + (t + 1) = b + t + 2 := by omega
      have e3 : b + (t + 2) = b + t + 2 := by omega
      rw [e1] at ih'
      rw [e2]
      rw [e3] at hz
      have hprod : 0 ≤ ((ε : ℝ) * u f (b + t + 1)) * ((ε : ℝ) * u f (b + t + 2)) := by
        have : ((ε : ℝ) * u f (b + t + 1)) * ((ε : ℝ) * u f (b + t + 2))
            = (ε * ε) * (u f (b + t + 1) * u f (b + t + 2)) := by ring
        rw [this, hεsq, one_mul]; exact hn
      have hnn : 0 ≤ (ε : ℝ) * u f (b + t + 2) := by
        by_contra hneg
        push Not at hneg
        nlinarith
      have hne' : (ε : ℝ) * u f (b + t + 2) ≠ 0 := by
        intro h0
        have : u f (b + t + 2) = (ε * ε) * u f (b + t + 2) := by rw [hεsq, one_mul]
        rw [mul_assoc, h0, mul_zero] at this
        exact hz this
      exact lt_of_le_of_ne hnn (Ne.symm hne')
  refine ⟨ε, hε, ?_⟩
  have habs : ∀ t ≤ J, (1 - (ε : ℝ) * u f (b + 1 + t)) = D f (b + 1 + t) := by
    intro t ht
    have hp := hpos' t ht
    unfold D
    congr 1
    have : |u f (b + 1 + t)| = |(ε : ℝ) * u f (b + 1 + t)| := by
      rw [abs_mul]; rcases hε with h | h <;> rw [h] <;> simp
    rw [this, abs_of_pos hp]
  rw [Finset.sum_congr rfl (fun t ht => habs t (by simp only [Finset.mem_range] at ht; omega))]
  have hWs : W = ∑ t ∈ range (J + 1), D f (b + (t + 1)) + D f (b + 0) := by
    rw [hW, Finset.sum_range_succ']
  have hD0 := hDnn 0
  have : ∀ t ∈ range (J + 1), D f (b + 1 + t) = D f (b + (t + 1)) := by
    intro t _; congr 1; omega
  rw [Finset.sum_congr rfl this]
  linarith [hWs]

/-- Theorem 7.3 from Theorem 7.2 and Lemma 7.7. Put `k = b + J + 1` (so the window
`k-J-1 ≤ i ≤ k` is `b ≤ i ≤ b+J+1`) and let `B` be alternative (b) of both theorems. If
Theorem 7.2 holds at `k` for both signs (hypothesis `h72`, which rests on the variance bound), then
`Σ_{b ≤ i ≤ b+J+1} D_i ≥ 0.2248` or `B`. Here `b ≥ 4` (in the paper `k - J_* - 1 ≥ 4`). -/
theorem window_of_levelsign (hf : IsCMSign f) (b J : ℕ) (hb : 4 ≤ b) (B : Prop)
    (h72 : ∀ ε : ℤ, (ε = 1 ∨ ε = -1) →
      0.2248 ≤ ∑ t ∈ range (J + 1), (1 - ε * u f (b + 1 + t)) ∨ B) :
    0.2248 ≤ ∑ t ∈ range (J + 2), D f (b + t) ∨ B := by
  have h16 : (16 : ℝ) ≤ 2 ^ b := by
    calc (16 : ℝ) = 2 ^ 4 := by norm_num
      _ ≤ 2 ^ b := pow_le_pow_right₀ (by norm_num) hb
  have hθ : (0.2248 : ℝ) ≤ 1 / 3 - 1 / 2 ^ b := by
    have : (1 : ℝ) / 2 ^ b ≤ 1 / 16 := one_div_le_one_div_of_le (by norm_num) h16
    linarith
  rcases window_dichotomy hf b J (by omega) 0.2248 hθ with h | ⟨ε, hε, hle⟩
  · exact Or.inl h
  · rcases h72 ε hε with h | h
    · exact Or.inl (h.trans hle)
    · exact Or.inr h

/-- Corollary 7.4(i) from Corollary 7.4(ii) and Lemma 7.7: with `k = b + J + 1`, if
`Σ_{k-J ≤ i ≤ k} (1 - ε u_i) ≥ 0.776` for both signs, then
`Σ_{k-J-1 ≤ i ≤ k} D_i ≥ 1/3 - 2^{J+1-k} = 1/3 - 2^{-b}`. -/
theorem levels_window (hf : IsCMSign f) (b J : ℕ) (hb : 2 ≤ b)
    (h : ∀ ε : ℤ, (ε = 1 ∨ ε = -1) → 0.776 ≤ ∑ t ∈ range (J + 1), (1 - ε * u f (b + 1 + t))) :
    1 / 3 - 1 / 2 ^ b ≤ ∑ t ∈ range (J + 2), D f (b + t) := by
  rcases window_dichotomy hf b J hb (1 / 3 - 1 / 2 ^ b) le_rfl with h' | ⟨ε, hε, hle⟩
  · exact h'
  · have h1 := h ε hε
    have : (0 : ℝ) < 1 / 2 ^ b := by positivity
    linarith

/-! ## Corollary 7.4(iii): the bound for `R(2^k)` from the window bound -/

lemma geom_two (k : ℕ) : ∑ i ∈ range k, (2 : ℝ) ^ i = 2 ^ k - 1 := by
  induction k with
  | zero => simp
  | succ k ih => rw [Finset.sum_range_succ, ih, pow_succ]; ring

/-- Corollary 7.4(iii) from (ii): with `k = b + J + 1`, if `Σ_{k-J ≤ i ≤ k} (1 - ε u_i) ≥ 0.776`
for both signs, then `|R_f(2^k)| ≤ (1 - 0.388 · 2^{-J}) 2^k`. Uses
`1 - ε R_f(2^k)/2^k = 2^{-k} + Σ_{i ≤ k} 2^{-(k-i+1)} (1 - ε u_i)`. -/
theorem levels_R_bound (hf : IsCMSign f) (b J : ℕ)
    (h : ∀ ε : ℤ, (ε = 1 ∨ ε = -1) → 0.776 ≤ ∑ t ∈ range (J + 1), (1 - ε * u f (b + 1 + t))) :
    |(R f (2 ^ (b + J + 1)) : ℝ)| ≤ (1 - 0.388 / 2 ^ J) * 2 ^ (b + J + 1) := by
  have hU : ∀ i, (U f (i + 1) : ℝ) = 2 ^ i * u f (i + 1) := by
    intro i; unfold u; simp only [Nat.add_sub_cancel]; field_simp
  have hR : (R f (2 ^ (b + J + 1)) : ℝ) = ∑ i ∈ range (b + (J + 1)), 2 ^ i * u f (i + 1) := by
    rw [R_two_pow hf, show b + J + 1 = b + (J + 1) by ring]; push_cast
    exact Finset.sum_congr rfl (fun i _ => hU i)
  have key : ∀ ε : ℤ, (ε = 1 ∨ ε = -1) →
      ε * (R f (2 ^ (b + J + 1)) : ℝ) ≤ (1 - 0.388 / 2 ^ J) * 2 ^ (b + J + 1) := by
    intro ε hε
    have hone : ∀ i, 0 ≤ 1 - (ε : ℝ) * u f (i + 1) := by
      intro i
      have h1 := abs_u_le_one hf (i + 1) (by omega)
      have h2 := le_abs_self (u f (i + 1))
      have h3 := neg_abs_le (u f (i + 1))
      rcases hε with h | h <;> rw [h] <;> push_cast <;> linarith
    have hterm : ∀ i, 0 ≤ (2 : ℝ) ^ i * (1 - ε * u f (i + 1)) :=
      fun i => mul_nonneg (by positivity) (hone i)
    have hsplit : ∑ i ∈ range (b + (J + 1)), (2 : ℝ) ^ i * (1 - ε * u f (i + 1))
        = ∑ i ∈ range b, (2 : ℝ) ^ i * (1 - ε * u f (i + 1)) +
          ∑ t ∈ range (J + 1), (2 : ℝ) ^ (b + t) * (1 - ε * u f (b + t + 1)) :=
      Finset.sum_range_add _ _ _
    have hfirst : 0 ≤ ∑ i ∈ range b, (2 : ℝ) ^ i * (1 - ε * u f (i + 1)) :=
      Finset.sum_nonneg (fun i _ => hterm i)
    have hsecond : (2 : ℝ) ^ b * ∑ t ∈ range (J + 1), (1 - ε * u f (b + 1 + t)) ≤
        ∑ t ∈ range (J + 1), (2 : ℝ) ^ (b + t) * (1 - ε * u f (b + t + 1)) := by
      rw [Finset.mul_sum]
      apply Finset.sum_le_sum
      intro t _
      have e : b + 1 + t = b + t + 1 := by omega
      rw [e]
      have hpow : (2 : ℝ) ^ b ≤ 2 ^ (b + t) := pow_le_pow_right₀ (by norm_num) (by omega)
      exact mul_le_mul_of_nonneg_right hpow (hone (b + t))
    have hexp : (2 : ℝ) ^ (b + (J + 1)) - ε * (R f (2 ^ (b + J + 1)) : ℝ)
        = 1 + ∑ i ∈ range (b + (J + 1)), (2 : ℝ) ^ i * (1 - ε * u f (i + 1)) := by
      rw [hR, Finset.mul_sum]
      have : ∑ i ∈ range (b + (J + 1)), (2 : ℝ) ^ i * (1 - ε * u f (i + 1))
          = ∑ i ∈ range (b + (J + 1)), (2 : ℝ) ^ i -
            ∑ i ∈ range (b + (J + 1)), (ε : ℝ) * (2 ^ i * u f (i + 1)) := by
        rw [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl (fun i _ => by ring)
      rw [this, geom_two]; ring
    have h1 := h ε hε
    have hpb : (0 : ℝ) < 2 ^ b := by positivity
    have hpJ : (0 : ℝ) < 2 ^ J := by positivity
    have e2 : (2 : ℝ) ^ (b + J + 1) = 2 ^ b * 2 ^ J * 2 := by rw [pow_add, pow_add]; ring
    have e3 : (0.388 : ℝ) / 2 ^ J * 2 ^ (b + J + 1) = 0.776 * 2 ^ b := by
      rw [e2]; field_simp; ring
    have e4 : (2 : ℝ) ^ (b + (J + 1)) = 2 ^ (b + J + 1) := by rw [← add_assoc]
    have := mul_le_mul_of_nonneg_left h1 hpb.le
    rw [hsplit] at hexp
    linarith
  rw [abs_le]
  constructor
  · have := key (-1) (Or.inr rfl); push_cast at this; linarith
  · have := key 1 (Or.inl rfl); push_cast at this; linarith

/-! ## Lemmas 7.5 and 7.6 -/

/-- Lemma 7.5, the pointwise step, with `P = 2^{j-1}`: for odd `v < P` put `n = P - v`. If
`n ∉ B*_{2^j}(ε)` and `v ∉ B*_{2^{j-1}}(ε)`, then `f(P + v) = f(v)`; so `v ∈ T_j` forces
`n ∈ B*_{2^j}(ε) ∩ [1, 2^{j-1})` or `v ∈ B*_{2^{j-1}}(ε)`. -/
theorem oddtower_step (hf : IsCMSign f) {P v : ℕ} {ε : ℤ} (hv : v < P)
    (h1 : f (P - v) * f (2 * P - (P - v)) = ε) (h2 : f v * f (P - v) = ε) :
    f (P + v) = f v := by
  have e : 2 * P - (P - v) = P + v := by omega
  rw [e] at h1
  have s := hf.sq_eq_one (show 0 < P - v by omega)
  calc f (P + v) = (f (P - v) * f (P - v)) * f (P + v) := by rw [s, one_mul]
    _ = f (P - v) * (f (P - v) * f (P + v)) := by ring
    _ = f (P - v) * (f v * f (P - v)) := by rw [h1, h2]
    _ = (f (P - v) * f (P - v)) * f v := by ring
    _ = f v := by rw [s, one_mul]

/-- Lemma 7.5, the summation. With `a_i = 1 - ε u_i ≥ 0` written `b_t = a_{k-J+t}` and
`|T_j| ≤ 2^{j-3} (a_j + a_{j-1})`, the weights `2^{k-j} 2^{j-3} = 2^{k-3} = c` are constant, and
`Σ_{k-J < j ≤ k} c (a_j + a_{j-1}) ≤ 2c Σ_{k-J ≤ i ≤ k} a_i`. -/
theorem oddtower_sum (b : ℕ → ℝ) (hb : ∀ t, 0 ≤ b t) (J : ℕ) (c : ℝ) (hc : 0 ≤ c) :
    ∑ t ∈ range J, c * (b (t + 1) + b t) ≤ 2 * c * ∑ t ∈ range (J + 1), b t := by
  rw [← Finset.mul_sum, Finset.sum_add_distrib]
  have h1 : ∑ t ∈ range J, b (t + 1) ≤ ∑ t ∈ range (J + 1), b t := by
    rw [Finset.sum_range_succ']; linarith [hb 0]
  have h2 : ∑ t ∈ range J, b t ≤ ∑ t ∈ range (J + 1), b t := by
    rw [Finset.sum_range_succ]; linarith [hb J]
  nlinarith

/-- Lemma 7.6, the real-inequality step: from `(1 - 2δ)_+² ≤ A`, where `A = Σ_b A_b²/(φ(Q) s²)`
(Lemma 2.8(ii)), and `2δ ≤ W = Σ_{k-J ≤ i ≤ k} (1 - ε u_i)` (Lemma 7.5 with `φ(Q) s = N/2`),
`W ≥ 1 - √A`. -/
theorem rawwindow_arith (W δ A : ℝ) (h1 : (max (1 - 2 * δ) 0) ^ 2 ≤ A) (h2 : 2 * δ ≤ W) :
    1 - Real.sqrt A ≤ W := by
  have h3 := Real.abs_le_sqrt h1
  have h4 : 1 - 2 * δ ≤ |max (1 - 2 * δ) 0| := (le_max_left _ _).trans (le_abs_self _)
  linarith

/-! ## The arithmetic of Theorem 7.2 and Corollary 7.4 -/

/-- Theorem 7.2 (non-real `χ₁`) and Corollary 7.4(ii): `1 - √0.05 > 0.776`. -/
theorem sqrt_window_bound : (0.776 : ℝ) < 1 - Real.sqrt 0.05 := by
  have : Real.sqrt 0.05 < 0.224 := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

/-- The cubic behind the bound `h(0.71) < 0.7752` of Theorem 7.2:
`0.025 (1 - γ) < (1 + γ)(0.7752 - γ)²` for `0 ≤ γ ≤ 0.71`. -/
theorem levelsign_poly (γ : ℝ) (h0 : 0 ≤ γ) (h1 : γ ≤ 0.71) :
    0.025 * (1 - γ) < (1 + γ) * (0.7752 - γ) ^ 2 := by
  have a : 0 ≤ 0.71 - γ := by linarith
  nlinarith [mul_nonneg a a, mul_nonneg (mul_nonneg a a) h0, a]

/-- Theorem 7.2, real `χ₁`: `γ + (0.025 (1 - γ)/(1 + γ))^{1/2} < 0.7752` for `0 ≤ γ ≤ 0.71`
(the paper bounds it by its value at `0.71`, using monotonicity; here the whole range is
checked). -/
theorem levelsign_h_bound (γ : ℝ) (h0 : 0 ≤ γ) (h1 : γ ≤ 0.71) :
    γ + Real.sqrt (0.025 * (1 - γ) / (1 + γ)) < 0.7752 := by
  have hp := levelsign_poly γ h0 h1
  have hpos : 0 < 1 + γ := by linarith
  have : Real.sqrt (0.025 * (1 - γ) / (1 + γ)) < 0.7752 - γ := by
    rw [Real.sqrt_lt' (by linarith), div_lt_iff₀ hpos]; nlinarith
  linarith

/-- The value at `γ = 0.71`: `0.71 + (0.025 · 0.29 / 1.71)^{1/2} < 0.7752`. -/
theorem levelsign_h_value : (0.71 : ℝ) + Real.sqrt (0.025 * 0.29 / 1.71) < 0.7752 := by
  have := levelsign_h_bound 0.71 (by norm_num) le_rfl
  have e : (0.025 : ℝ) * 0.29 / 1.71 = 0.025 * (1 - 0.71) / (1 + 0.71) := by norm_num
  rw [e]; exact this

/-- Theorem 7.2, the variance of the two group means: with `c = p X₊ - (1 - p) X₋`,
`p (X₊ - c)² + (1 - p)(X₋ + c)² = p (1 - p)(X₊ + X₋)²`. -/
theorem levelsign_variance_identity (p Xp Xm : ℝ) :
    p * (Xp - (p * Xp - (1 - p) * Xm)) ^ 2 + (1 - p) * (Xm + (p * Xp - (1 - p) * Xm)) ^ 2
      = p * (1 - p) * (Xp + Xm) ^ 2 := by ring

lemma levelsign_real_half (p Xp Xm : ℝ) (hp : 1 / 2 ≤ p) (hp1 : p < 1) (hγ : 2 * p - 1 ≤ 0.71)
    (hXp : Xp ≤ 1) (hV : p * (1 - p) * (Xp + Xm) ^ 2 ≤ 0.025) :
    p * Xp + (1 - p) * Xm < 0.7752 := by
  have hγ0 : 0 ≤ 2 * p - 1 := by linarith
  have e : p * Xp + (1 - p) * Xm = (2 * p - 1) * Xp + (1 - p) * (Xp + Xm) := by ring
  rw [e]
  have h1 : (2 * p - 1) * Xp ≤ 2 * p - 1 := by nlinarith
  by_contra hc
  have hz : 0.7752 - (2 * p - 1) ≤ (1 - p) * (Xp + Xm) := by linarith
  have hz0 : 0 ≤ 0.7752 - (2 * p - 1) := by linarith
  have hz2 : (0.7752 - (2 * p - 1)) ^ 2 ≤ ((1 - p) * (Xp + Xm)) ^ 2 := pow_le_pow_left₀ hz0 hz 2
  have hq : (1 + (2 * p - 1)) * ((1 - p) * (Xp + Xm)) ^ 2 ≤ 0.025 * (1 - (2 * p - 1)) := by
    have : (1 + (2 * p - 1)) * ((1 - p) * (Xp + Xm)) ^ 2
        = 2 * (1 - p) * (p * (1 - p) * (Xp + Xm) ^ 2) := by ring
    rw [this]; nlinarith
  have hpoly := levelsign_poly (2 * p - 1) hγ0 hγ
  nlinarith [mul_le_mul_of_nonneg_left hz2 (show (0 : ℝ) ≤ 1 + (2 * p - 1) by linarith)]

/-- Theorem 7.2, real `χ₁`, the core inequality. Let `p` be the proportion of classes with
`g_b = 1` (so `γ = 2p - 1`, `|γ| ≤ 0.71`), `X₊, X₋ ≤ 1` the two group means of `x_b`, and
`p(1-p)(X₊ + X₋)² ≤ 0.025` (the variance bound, through `levelsign_variance_identity`). Then
`1 - 2δ = p X₊ + (1 - p) X₋ < 0.7752`, i.e. `2δ > 0.2248`. -/
theorem levelsign_real_case (p Xp Xm : ℝ) (hp0 : 0 < p) (hp1 : p < 1) (hγ : |2 * p - 1| ≤ 0.71)
    (hXp : Xp ≤ 1) (hXm : Xm ≤ 1) (hV : p * (1 - p) * (Xp + Xm) ^ 2 ≤ 0.025) :
    p * Xp + (1 - p) * Xm < 0.7752 := by
  rcases le_or_gt (1 / 2) p with h | h
  · exact levelsign_real_half p Xp Xm h hp1 (le_of_abs_le hγ) hXp hV
  · have hγ' := neg_le_of_abs_le hγ
    have hV' : (1 - p) * (1 - (1 - p)) * (Xm + Xp) ^ 2 ≤ 0.025 := by
      have : (1 - p) * (1 - (1 - p)) * (Xm + Xp) ^ 2 = p * (1 - p) * (Xp + Xm) ^ 2 := by ring
      linarith
    have := levelsign_real_half (1 - p) Xm Xp (by linarith) (by linarith) (by linarith) hXm hV'
    have e : (1 - p) * Xm + (1 - (1 - p)) * Xp = p * Xp + (1 - p) * Xm := by ring
    linarith

/-- Corollary 7.4, real `χ₁`: from `V(χ₁) ≤ 0.025 φ s²` and `|S(χ₁)| ≤ 0.15 φ s`,
`Σ_b A_b² = V(χ₁) + |S(χ₁)|²/φ ≤ (0.025 + 0.15²) φ s² ≤ 0.05 φ s²`. -/
theorem levels_energy_arith (V S φ s : ℝ) (hφ : 0 < φ) (hV : V ≤ 0.025 * φ * s ^ 2)
    (hS : |S| ≤ 0.15 * φ * s) : V + S ^ 2 / φ ≤ 0.05 * φ * s ^ 2 := by
  have h1 : S ^ 2 ≤ (0.15 * φ * s) ^ 2 := by
    rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hS 2
  have h2 : S ^ 2 / φ ≤ 0.0225 * φ * s ^ 2 := by
    rw [div_le_iff₀ hφ]; nlinarith
  have h3 : 0 ≤ φ * s ^ 2 := by positivity
  linarith

/-- The constants of Theorem 7.3 and Corollary 7.4: `0.025 + 0.15² ≤ 0.05`,
`(4 - 12/16)/12 = 13/48 = 1/3 - 1/16 > 0.2248`, and `0.776 · 2^{-1} = 0.388`. -/
theorem levels_constants :
    (0.025 : ℝ) + 0.15 ^ 2 ≤ 0.05 ∧ ((4 : ℝ) - 12 / 16) / 12 = 13 / 48 ∧
      (13 : ℝ) / 48 = 1 / 3 - 1 / 16 ∧ (0.2248 : ℝ) < 13 / 48 ∧ (0.776 : ℝ) / 2 = 0.388 := by
  norm_num

end LiouvilleCK

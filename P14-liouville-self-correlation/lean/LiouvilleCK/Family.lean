import LiouvilleCK.Basic

/-!
# Section 10: elementary parts of the family argument

* `class_split`: the class splitting in the proof of Lemma 10.4,
  `R(mQ) - R(m) = Σ_{t<m} Σ_{0<a<Q} f(tQ + a) f((Q - a) + (m - 1 - t)Q)`.
* `reflect_pair_le`: the Cauchy–Schwarz step `Σ_{0<a<Q} u_a u_{Q-a} ≤ Σ_{a<Q} u_a²`
  (applied pointwise in `θ` to `u_a = |U_a(θ)|`).
* `markov_count`, `family_gap`, `family_count_arith`: the three steps of the counting in
  Corollary 10.5(i); `family_count`: the assembled bound `≤ (3/2) ε M`.
* `reflectAt`, `R_reflectAt`, `reflectAt_eq_of_ge`, `reflectAt_eq_of_two_mul_le`,
  `reflectAt_sign`: the function `g` of Proposition 10.13 and part (i).

The analytic statements (Bessel, Parseval, the twisted variance bounds) are not formalized.
-/

namespace LiouvilleCK

open Finset

variable {f : ℕ → ℤ}

/-! ## Lemma 10.4: splitting `[0, mQ)` into residue classes -/

lemma sum_range_mul_split (F : ℕ → ℤ) (m Q : ℕ) :
    ∑ n ∈ range (m * Q), F n = ∑ t ∈ range m, ∑ a ∈ range Q, F (t * Q + a) := by
  induction m with
  | zero => simp
  | succ k ih =>
    rw [Nat.succ_mul, Finset.sum_range_add, ih, Finset.sum_range_succ]

lemma sum_range_eq_zero_add_Ioo (G : ℕ → ℤ) {N : ℕ} (hN : 0 < N) :
    ∑ n ∈ range N, G n = G 0 + ∑ n ∈ Ioo 0 N, G n := by
  have h : range N = insert 0 (Ioo 0 N) := by
    ext n; simp only [mem_range, mem_insert, mem_Ioo]; omega
  rw [h, Finset.sum_insert (by simp)]

/-- The class splitting of Lemma 10.4: only the classes `a ≠ 0` contribute to `R(mQ) - R(m)`,
and the class `a` pairs with the class `Q - a`. -/
theorem class_split (hf : IsCMSign f) (m Q : ℕ) (hQ : 0 < Q) :
    R f (m * Q) - R f m =
      ∑ t ∈ range m, ∑ a ∈ Ioo 0 Q, f (t * Q + a) * f ((Q - a) + (m - 1 - t) * Q) := by
  rcases Nat.eq_zero_or_pos m with rfl | hm
  · simp [R]
  set G : ℕ → ℤ := fun n => f n * f (m * Q - n) with hG
  have h1 : ∑ n ∈ range (m * Q), G n = G 0 + R f (m * Q) := by
    rw [sum_range_eq_zero_add_Ioo G (Nat.mul_pos hm hQ)]; rfl
  have h2 := sum_range_mul_split G m Q
  have h3 : ∀ t ∈ range m, ∑ a ∈ range Q, G (t * Q + a)
      = G (t * Q) + ∑ a ∈ Ioo 0 Q, G (t * Q + a) := by
    intro t _
    rw [sum_range_eq_zero_add_Ioo _ hQ]; simp
  rw [Finset.sum_congr rfl h3, Finset.sum_add_distrib] at h2
  have h4 : ∑ t ∈ range m, G (t * Q) = G 0 + R f m := by
    rw [sum_range_eq_zero_add_Ioo (fun t => G (t * Q)) hm]
    congr 1
    · simp
    · unfold R
      apply Finset.sum_congr rfl
      intro t ht
      rw [mem_Ioo] at ht
      simp only [hG]
      have e : m * Q - t * Q = (m - t) * Q := (Nat.sub_mul m t Q).symm
      rw [e, hf.mul, hf.mul]
      have hq := hf.sq_eq_one hQ
      calc f t * f Q * (f (m - t) * f Q) = (f Q * f Q) * (f t * f (m - t)) := by ring
        _ = f t * f (m - t) := by rw [hq, one_mul]
  have h5 : ∀ t ∈ range m, ∑ a ∈ Ioo 0 Q, G (t * Q + a)
      = ∑ a ∈ Ioo 0 Q, f (t * Q + a) * f ((Q - a) + (m - 1 - t) * Q) := by
    intro t ht
    apply Finset.sum_congr rfl
    intro a ha
    rw [mem_range] at ht
    rw [mem_Ioo] at ha
    simp only [hG]
    have em : m * Q = t * Q + Q + (m - 1 - t) * Q := by
      have : m = t + 1 + (m - 1 - t) := by omega
      conv_lhs => rw [this]
      ring
    rw [em]
    generalize t * Q = A
    generalize (m - 1 - t) * Q = B
    congr 2
    omega
  rw [Finset.sum_congr rfl h5] at h2
  linarith

/-- The Cauchy–Schwarz step of Lemma 10.4: `Σ_{0<a<Q} u_a u_{Q-a} ≤ Σ_{a<Q} u_a²`. -/
theorem reflect_pair_le (u : ℕ → ℝ) (Q : ℕ) :
    ∑ a ∈ Ioo 0 Q, u a * u (Q - a) ≤ ∑ a ∈ range Q, u a ^ 2 := by
  have h1 : ∑ a ∈ Ioo 0 Q, u (Q - a) ^ 2 = ∑ a ∈ Ioo 0 Q, u a ^ 2 := by
    apply Finset.sum_nbij' (fun a => Q - a) (fun a => Q - a)
    · intro a ha; simp only [mem_Ioo] at ha ⊢; omega
    · intro a ha; simp only [mem_Ioo] at ha ⊢; omega
    · intro a ha; simp only [mem_Ioo] at ha ⊢; omega
    · intro a ha; simp only [mem_Ioo] at ha ⊢; omega
    · intro a _; rfl
  have h2 : ∑ a ∈ Ioo 0 Q, u a ^ 2 ≤ ∑ a ∈ range Q, u a ^ 2 := by
    apply Finset.sum_le_sum_of_subset_of_nonneg
    · intro a ha; simp only [mem_Ioo, mem_range] at ha ⊢; omega
    · intros; positivity
  have h3 : ∑ a ∈ Ioo 0 Q, u a * u (Q - a)
      ≤ ∑ a ∈ Ioo 0 Q, (u a ^ 2 + u (Q - a) ^ 2) / 2 := by
    apply Finset.sum_le_sum
    intro a _
    nlinarith [sq_nonneg (u a - u (Q - a))]
  rw [← Finset.sum_div, Finset.sum_add_distrib, h1] at h3
  linarith

/-! ## Corollary 10.5(i): the counting -/

/-- Markov's inequality in the form used in Corollary 10.5. -/
theorem markov_count (e : ℕ → ℝ) (S : Finset ℕ) {B T : ℝ} (hT : 0 < T)
    (hsum : ∑ m ∈ S, e m ^ 2 ≤ B) :
    ((S.filter (fun m => T ≤ |e m|)).card : ℝ) * T ^ 2 ≤ B := by
  calc ((S.filter (fun m => T ≤ |e m|)).card : ℝ) * T ^ 2
        = ∑ m ∈ S.filter (fun m => T ≤ |e m|), T ^ 2 := by
          rw [Finset.sum_const, nsmul_eq_mul]
    _ ≤ ∑ m ∈ S.filter (fun m => T ≤ |e m|), e m ^ 2 := by
          apply Finset.sum_le_sum
          intro m hm
          rw [mem_filter] at hm
          have h := hm.2
          have : T ^ 2 ≤ |e m| ^ 2 := by
            exact pow_le_pow_left₀ hT.le h 2
          simpa [sq_abs] using this
    _ ≤ ∑ m ∈ S, e m ^ 2 :=
          Finset.sum_le_sum_of_subset_of_nonneg (filter_subset _ _)
            (fun _ _ _ => sq_nonneg _)
    _ ≤ B := hsum

/-- The gap in Corollary 10.5(i): if `εM < m`, `|R(mQ)| > ε m Q`, `|R(m)| ≤ m` and
`Q ≥ 2/ε²`, then `|R(mQ) - R(m)| ≥ ε² M Q / 2`. -/
theorem family_gap {ε M Q m R r : ℝ} (hε : 0 < ε) (hε1 : ε ≤ 1) (hQ : 2 / ε ^ 2 ≤ Q)
    (hM : 0 < M) (hm : ε * M < m) (hR : ε * m * Q < |R|) (hr : |r| ≤ m) :
    ε ^ 2 * M * Q / 2 ≤ |R - r| := by
  have hε2 : 0 < ε ^ 2 := by positivity
  have hQ' : 2 ≤ ε ^ 2 * Q := by
    have := mul_le_mul_of_nonneg_left hQ hε2.le
    rwa [mul_div_cancel₀ _ hε2.ne'] at this
  have hεQ : 2 ≤ ε * Q := by nlinarith
  have h1 : |R| - |r| ≤ |R - r| := abs_sub_abs_le_abs_sub R r
  have hεM : 0 < ε * M := by positivity
  have h2 : ε * M * (ε * Q - 1) ≤ m * (ε * Q - 1) :=
    mul_le_mul_of_nonneg_right hm.le (by linarith)
  nlinarith

/-- The arithmetic of Corollary 10.5(i): `(ε⁵/8) M³ Q² / (ε² M Q / 2)² = ε M / 2`. -/
theorem family_count_arith {ε M Q : ℝ} (hε : 0 < ε) (hM : 0 < M) (hQ : 0 < Q) :
    (ε ^ 5 / 8 * M ^ 3 * Q ^ 2) / (ε ^ 2 * M * Q / 2) ^ 2 = ε * M / 2 := by
  field_simp
  ring

/-- Corollary 10.5(i), assembled from `family_gap`, `markov_count` and the identity
`(ε⁵/8) M³ Q² = (ε M / 2) (ε² M Q / 2)²` (the arithmetic of `family_count_arith`): if `Σ_{1 ≤ m ≤ M} (R(mQ) - R(m))² ≤ (ε⁵/8) M³ Q²`, `|R(m)| ≤ m` for every
`m` and `Q ≥ 2/ε²`, then at most `(3/2) ε M` of the `m ∈ [1, M]` have `|R(mQ)| > ε m Q`.
Here `Rb m` stands for `R(mQ)` and `Rs m` for `R(m)`. -/
theorem family_count (Rb Rs : ℕ → ℝ) {ε Q : ℝ} {M : ℕ}
    (hε : 0 < ε) (hε1 : ε ≤ 1) (hM : 0 < M) (hQ : 2 / ε ^ 2 ≤ Q)
    (hRs : ∀ m : ℕ, |Rs m| ≤ m)
    (hsum : ∑ m ∈ Icc 1 M, (Rb m - Rs m) ^ 2 ≤ ε ^ 5 / 8 * (M : ℝ) ^ 3 * Q ^ 2) :
    (((Icc 1 M).filter (fun m : ℕ => ε * m * Q < |Rb m|)).card : ℝ) ≤ 3 / 2 * ε * M := by
  have hMr : (0 : ℝ) < M := by exact_mod_cast hM
  have hQpos : 0 < Q := lt_of_lt_of_le (by positivity) hQ
  have hT : 0 < ε ^ 2 * (M : ℝ) * Q / 2 := by positivity
  have hsub : (Icc 1 M).filter (fun m : ℕ => ε * m * Q < |Rb m|) ⊆
      (Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M) ∪
      (Icc 1 M).filter (fun m : ℕ => ε ^ 2 * (M : ℝ) * Q / 2 ≤ |Rb m - Rs m|) := by
    intro m hm
    rw [mem_filter] at hm
    rw [mem_union, mem_filter, mem_filter]
    by_cases h : (m : ℝ) ≤ ε * M
    · exact Or.inl ⟨hm.1, h⟩
    · exact Or.inr ⟨hm.1, family_gap hε hε1 hQ hMr (not_le.mp h) hm.2 (hRs m)⟩
  have hcard := (Finset.card_le_card hsub).trans (Finset.card_union_le _ _)
  have hsmall : (((Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M)).card : ℝ) ≤ ε * M := by
    have h1 : (Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M) ⊆ Icc 1 ⌊ε * (M : ℝ)⌋₊ := by
      intro m hm
      rw [mem_filter, mem_Icc] at hm
      rw [mem_Icc]
      exact ⟨hm.1.1, Nat.le_floor hm.2⟩
    have h2 := Finset.card_le_card h1
    rw [Nat.card_Icc] at h2
    have h3 : ((⌊ε * (M : ℝ)⌋₊ : ℕ) : ℝ) ≤ ε * M := Nat.floor_le (by positivity)
    have h4 : ((Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M)).card ≤ ⌊ε * (M : ℝ)⌋₊ := by
      omega
    have h5 : (((Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M)).card : ℝ)
        ≤ ((⌊ε * (M : ℝ)⌋₊ : ℕ) : ℝ) := by exact_mod_cast h4
    linarith
  have hlarge : (((Icc 1 M).filter
      (fun m : ℕ => ε ^ 2 * (M : ℝ) * Q / 2 ≤ |Rb m - Rs m|)).card : ℝ) ≤ ε * M / 2 := by
    have hm := markov_count (fun m => Rb m - Rs m) (Icc 1 M) hT hsum
    have hB : ε ^ 5 / 8 * (M : ℝ) ^ 3 * Q ^ 2 = ε * M / 2 * (ε ^ 2 * (M : ℝ) * Q / 2) ^ 2 := by
      ring
    rw [hB] at hm
    exact le_of_mul_le_mul_right hm (by positivity)
  have hcard' : (((Icc 1 M).filter (fun m : ℕ => ε * m * Q < |Rb m|)).card : ℝ) ≤
      (((Icc 1 M).filter (fun m : ℕ => (m : ℝ) ≤ ε * M)).card : ℝ) +
      (((Icc 1 M).filter
        (fun m : ℕ => ε ^ 2 * (M : ℝ) * Q / 2 ≤ |Rb m - Rs m|)).card : ℝ) := by
    exact_mod_cast hcard
  linarith

/-! ## Proposition 10.13: the reflected function -/

/-- `g(n) = f(Q - n)` for `Q/2 < n < Q`, and `g(n) = f(n)` otherwise. -/
def reflectAt (f : ℕ → ℤ) (Q : ℕ) (n : ℕ) : ℤ :=
  if Q < 2 * n ∧ n < Q then f (Q - n) else f n

/-- `g` agrees with `f` from `Q` on: in each class modulo `Q` only the least element can change. -/
theorem reflectAt_eq_of_ge {Q n : ℕ} (h : Q ≤ n) : reflectAt f Q n = f n := by
  unfold reflectAt
  rw [if_neg]; omega

/-- `g` agrees with `f` on `[0, Q/2]`. -/
theorem reflectAt_eq_of_two_mul_le {Q n : ℕ} (h : 2 * n ≤ Q) : reflectAt f Q n = f n := by
  unfold reflectAt
  rw [if_neg]; omega

/-- `g` takes values `±1` on the positive integers. -/
theorem reflectAt_sign (hf : IsCMSign f) {Q n : ℕ} (hn : 0 < n) :
    reflectAt f Q n = 1 ∨ reflectAt f Q n = -1 := by
  unfold reflectAt
  split_ifs with h
  · exact hf.sign (Q - n) (by omega)
  · exact hf.sign n hn

/-- Proposition 10.13(i), pointwise: `g(n) g(Q - n) = 1` for `0 < n < Q`. -/
theorem reflectAt_term (hf : IsCMSign f) {Q n : ℕ} (hn : n ∈ Ioo 0 Q) :
    reflectAt f Q n * reflectAt f Q (Q - n) = 1 := by
  rw [mem_Ioo] at hn
  unfold reflectAt
  by_cases h1 : Q < 2 * n
  · rw [if_pos ⟨h1, hn.2⟩, if_neg (by omega)]
    exact hf.sq_eq_one (by omega)
  · rw [if_neg (by omega)]
    by_cases h2 : 2 * n < Q
    · rw [if_pos (by omega)]
      have e : Q - (Q - n) = n := by omega
      rw [e]
      exact hf.sq_eq_one hn.1
    · rw [if_neg (by omega)]
      have e : Q - n = n := by omega
      rw [e]
      exact hf.sq_eq_one hn.1

/-- Proposition 10.13(i): `R_g(Q) = Q - 1`. -/
theorem R_reflectAt (hf : IsCMSign f) {Q : ℕ} (hQ : 1 ≤ Q) :
    R (reflectAt f Q) Q = (Q : ℤ) - 1 := by
  unfold R
  rw [Finset.sum_congr rfl (fun n hn => reflectAt_term hf hn)]
  rw [Finset.sum_const, Nat.card_Ioo, nsmul_eq_mul, mul_one]
  have : Q - 0 - 1 + 1 = Q := by omega
  omega

end LiouvilleCK

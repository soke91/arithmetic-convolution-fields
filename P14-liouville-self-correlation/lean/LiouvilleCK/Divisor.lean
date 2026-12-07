import LiouvilleCK.Basic

/-!
# The divisor step of Corollary 6.6

For `h ∣ N`, the tower `B_N(ε) ∩ hℤ = h · B_{N/h}(ε)` (Lemma 2.2, formalized pointwise as
`tower_mem`) gives `|B_N(ε)| ≥ |B_{N/h}(ε)|`, and Lemma 2.1 at `N` and at `N/h` gives
`|R_f(N)| ≤ N - N/h + |R_f(N/h)|` (equation (7) in the proof of Corollary 6.6).
-/

namespace LiouvilleCK

open Finset

variable {f : ℕ → ℤ}

/-- `|B_{N/h}(ε)| ≤ |B_N(ε)|` for `h ∣ N`, through the injection `n ↦ h n`. -/
theorem card_bad_div_le (hf : IsCMSign f) {N h : ℕ} (hh : 0 < h) (hd : h ∣ N) (ε : ℤ) :
    (bad f (N / h) ε).card ≤ (bad f N ε).card := by
  apply Finset.card_le_card_of_injOn (fun n => h * n)
  · intro n hn
    simp only [Finset.mem_coe] at hn ⊢
    exact (tower_mem hf hh hd ε).2 hn
  · intro a _ b _ hab
    exact Nat.eq_of_mul_eq_mul_left hh hab

/-- Corollary 6.6, equation (7): `|R_f(N)| ≤ N - N/h + |R_f(N/h)|` for every divisor `h` of
`N ≥ 1`. -/
theorem R_div_le (hf : IsCMSign f) {N h : ℕ} (hh : 0 < h) (hd : h ∣ N) (hN : 0 < N) :
    |R f N| ≤ (N : ℤ) - ((N / h : ℕ) : ℤ) + |R f (N / h)| := by
  have hNh : 0 < N / h := Nat.div_pos (Nat.le_of_dvd hN hd) hh
  have key : ∀ ε : ℤ, (ε = 1 ∨ ε = -1) →
      ε * R f N ≤ (N : ℤ) - ((N / h : ℕ) : ℤ) + ε * R f (N / h) := by
    intro ε hε
    have h1 := R_eq hf N ε hε
    have h2 := R_eq hf (N / h) ε hε
    have hc : ((bad f (N / h) ε).card : ℤ) ≤ (bad f N ε).card := by
      exact_mod_cast card_bad_div_le hf hh hd ε
    rw [Nat.card_Ioo] at h1 h2
    have c1 : ((N - 0 - 1 : ℕ) : ℤ) = N - 1 := by omega
    have c2 : ((N / h - 0 - 1 : ℕ) : ℤ) = ((N / h : ℕ) : ℤ) - 1 := by omega
    rw [c1] at h1
    rw [c2] at h2
    have hεε : ε * ε = 1 := by rcases hε with rfl | rfl <;> norm_num
    rw [h1, h2, ← mul_assoc, ← mul_assoc, hεε, one_mul, one_mul]
    linarith
  rw [abs_le]
  have k1 := key 1 (Or.inl rfl)
  have k2 := key (-1) (Or.inr rfl)
  have a1 := le_abs_self (R f (N / h))
  have a2 := neg_abs_le (R f (N / h))
  constructor <;> linarith

/-- Corollary 6.6, the last line: if `|R(N/h)| ≤ (1 - c) N/h`, then
`N - N/h + |R(N/h)| ≤ (1 - c/h) N`. -/
theorem skip_arith (N h c r : ℝ) (hh : 0 < h) (hr : r ≤ (1 - c) * (N / h)) :
    N - N / h + r ≤ (1 - c / h) * N := by
  have : (1 - c / h) * N = N - N / h + (1 - c) * (N / h) := by field_simp; ring
  linarith

end LiouvilleCK

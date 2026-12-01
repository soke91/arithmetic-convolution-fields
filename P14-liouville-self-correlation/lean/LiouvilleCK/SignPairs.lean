import LiouvilleCK.Basic

/-!
# The four sign pairs

For `f` with values `±1` on `(0, N)`, the number of `n ∈ (0, N)` with `f n = σ` and `f (N - n) = τ`
is determined by `Σ f(n)` and `R_f(N)`: this is the identity behind Corollaries 1.2 and 1.8.
-/

namespace LiouvilleCK

open Finset

variable {f : ℕ → ℤ}

/-- The reflection `n ↦ N - n` permutes `(0, N)`. -/
lemma sum_reflect (N : ℕ) (g : ℕ → ℤ) :
    ∑ n ∈ Ioo 0 N, g (N - n) = ∑ n ∈ Ioo 0 N, g n := by
  apply Finset.sum_nbij' (fun n => N - n) (fun n => N - n)
  · intro a ha; simp only [Finset.mem_Ioo] at ha ⊢; omega
  · intro a ha; simp only [Finset.mem_Ioo] at ha ⊢; omega
  · intro a ha; simp only [Finset.mem_Ioo] at ha; omega
  · intro a ha; simp only [Finset.mem_Ioo] at ha; omega
  · intro a _; rfl

/-- For signs `σ, τ, a, b`, `(1 + σa)(1 + τb)` is `4` if `(a, b) = (σ, τ)` and `0` otherwise. -/
lemma pair_term {σ τ a b : ℤ} (hσ : σ = 1 ∨ σ = -1) (hτ : τ = 1 ∨ τ = -1)
    (ha : a = 1 ∨ a = -1) (hb : b = 1 ∨ b = -1) :
    (1 + σ * a) * (1 + τ * b) = if a = σ ∧ b = τ then 4 else 0 := by
  rcases hσ with rfl | rfl <;> rcases hτ with rfl | rfl <;>
    rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;> norm_num

/-- Corollaries 1.2 and 1.8, the identity:
`4 A_{σ,τ}(N) = (N - 1) + (σ + τ) Σ_{0<n<N} f(n) + σ τ R_f(N)`. -/
theorem sign_pair_count (hf : IsCMSign f) (N : ℕ) (σ τ : ℤ) (hσ : σ = 1 ∨ σ = -1)
    (hτ : τ = 1 ∨ τ = -1) :
    4 * (((Ioo 0 N).filter (fun n => f n = σ ∧ f (N - n) = τ)).card : ℤ)
      = ((Ioo 0 N).card : ℤ) + (σ + τ) * ∑ n ∈ Ioo 0 N, f n + σ * τ * R f N := by
  have key : ∑ n ∈ Ioo 0 N, (1 + σ * f n) * (1 + τ * f (N - n))
      = 4 * (((Ioo 0 N).filter (fun n => f n = σ ∧ f (N - n) = τ)).card : ℤ) := by
    rw [Finset.sum_congr rfl (fun n hn => pair_term hσ hτ
        (hf.sign n (Finset.mem_Ioo.1 hn).1)
        (hf.sign (N - n) (by have := Finset.mem_Ioo.1 hn; omega)))]
    rw [Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_const, nsmul_eq_mul]
    ring
  rw [← key]
  have expand : ∀ n, (1 + σ * f n) * (1 + τ * f (N - n))
      = 1 + σ * f n + τ * f (N - n) + σ * τ * (f n * f (N - n)) := fun n => by ring
  simp only [expand, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul, mul_one,
    ← Finset.mul_sum]
  rw [sum_reflect N f]
  unfold R
  ring

end LiouvilleCK

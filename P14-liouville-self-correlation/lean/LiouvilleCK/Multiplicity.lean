import Mathlib

/-!
# Section 11: the multiplicity bound (Lemma 11.2)

* `choose_split`: for all `ω r i`,
  `C(ω, r) ≤ C(r + i - 1, r) + C(r + i, r) · C(ω, r + i)`
  (the two cases `ω < r + i` and `ω ≥ r + i` of the proof).
* `sum_choose_split`: the same bound summed over a finite set `E`.
* `choose_factorials`: `C(r + i, r) · r! · i! = (r + i)!`, i.e. `C(r + i, r)/(r + i)! = 1/(r! i!)`.
* `omegaS`, `sum_choose_omegaS`: for a finite set `S` of primes and `ω_S(n) = #{p ∈ S : p ∣ n}`,
  `Σ_{1 ≤ n ≤ M} C(ω_S(n), j) = Σ_{T ⊆ S, |T| = j} ⌊M / ∏_{p ∈ T} p⌋`.

The last step of the lemma, `Σ_T 1/∏_{p ∈ T} p ≤ ℓ^j / j!` with `ℓ = Σ_{p ∈ S} 1/p`, is not
formalized.
-/

namespace LiouvilleCK

open Finset

/-- The pointwise step of Lemma 11.2. -/
theorem choose_split (ω r i : ℕ) :
    ω.choose r ≤ (r + i - 1).choose r + (r + i).choose r * ω.choose (r + i) := by
  rcases lt_or_ge ω (r + i) with h | h
  · have h' : ω ≤ r + i - 1 := by omega
    exact le_add_right (Nat.choose_le_choose r h')
  · have key := Nat.choose_mul (n := ω) (k := r + i) (s := r) (Nat.le_add_right r i)
    have hpos : 0 < (ω - r).choose (r + i - r) := Nat.choose_pos (by omega)
    calc ω.choose r ≤ ω.choose r * (ω - r).choose (r + i - r) :=
          Nat.le_mul_of_pos_right _ hpos
      _ = (r + i).choose r * ω.choose (r + i) := by rw [← key, mul_comm]
      _ ≤ _ := le_add_left le_rfl

/-- Lemma 11.2 before the counting step: the pointwise bound summed over `E`. -/
theorem sum_choose_split (E : Finset ℕ) (w : ℕ → ℕ) (r i : ℕ) :
    ∑ n ∈ E, (w n).choose r ≤
      (r + i - 1).choose r * E.card + (r + i).choose r * ∑ n ∈ E, (w n).choose (r + i) := by
  calc ∑ n ∈ E, (w n).choose r
        ≤ ∑ n ∈ E, ((r + i - 1).choose r + (r + i).choose r * (w n).choose (r + i)) :=
          Finset.sum_le_sum fun n _ => choose_split (w n) r i
    _ = _ := by
          rw [Finset.sum_add_distrib, Finset.sum_const, smul_eq_mul, Finset.mul_sum,
            mul_comm E.card]

/-- `C(r + i, r) · r! · i! = (r + i)!`. -/
theorem choose_factorials (r i : ℕ) :
    (r + i).choose r * r.factorial * i.factorial = (r + i).factorial := by
  have h := Nat.choose_mul_factorial_mul_factorial (Nat.le_add_right r i)
  rwa [Nat.add_sub_cancel_left] at h

/-- `ω_S(n)`, the number of elements of `S` dividing `n`. -/
def omegaS (S : Finset ℕ) (n : ℕ) : ℕ := (S.filter (· ∣ n)).card

lemma prod_dvd_iff (S T : Finset ℕ) (hS : ∀ p ∈ S, p.Prime) (hT : T ⊆ S) (n : ℕ) :
    (∏ p ∈ T, p) ∣ n ↔ ∀ p ∈ T, p ∣ n := by
  constructor
  · intro h p hp
    exact dvd_trans (Finset.dvd_prod_of_mem (fun q => q) hp) h
  · intro h
    exact Finset.prod_primes_dvd n (fun p hp => (hS p (hT hp)).prime) h

lemma choose_omegaS_eq_card (S : Finset ℕ) (hS : ∀ p ∈ S, p.Prime) (j n : ℕ) :
    (omegaS S n).choose j = ((S.powersetCard j).filter (fun T => (∏ p ∈ T, p) ∣ n)).card := by
  rw [omegaS, ← Finset.card_powersetCard]
  congr 1
  ext T
  simp only [mem_powersetCard, mem_filter]
  constructor
  · rintro ⟨hTsub, hcard⟩
    have hTS : T ⊆ S := fun p hp => (mem_filter.1 (hTsub hp)).1
    refine ⟨⟨hTS, hcard⟩, ?_⟩
    rw [prod_dvd_iff S T hS hTS]
    exact fun p hp => (mem_filter.1 (hTsub hp)).2
  · rintro ⟨⟨hTS, hcard⟩, hdvd⟩
    rw [prod_dvd_iff S T hS hTS] at hdvd
    exact ⟨fun p hp => mem_filter.2 ⟨hTS hp, hdvd p hp⟩, hcard⟩

/-- The counting step of Lemma 11.2: for a finite set `S` of primes,
`Σ_{1 ≤ n ≤ M} C(ω_S(n), j) = Σ_{T ⊆ S, |T| = j} ⌊M / ∏_{p ∈ T} p⌋`. -/
theorem sum_choose_omegaS (S : Finset ℕ) (hS : ∀ p ∈ S, p.Prime) (j M : ℕ) :
    ∑ n ∈ Ioc 0 M, (omegaS S n).choose j = ∑ T ∈ S.powersetCard j, M / ∏ p ∈ T, p := by
  simp_rw [choose_omegaS_eq_card S hS j, Finset.card_filter]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun T _ => ?_
  rw [← Finset.card_filter, Nat.Ioc_filter_dvd_card_eq_div]

end LiouvilleCK

import LiouvilleCK.Levels

/-!
# Remarks 7.9 and 7.13

`Hfun f η k` is the function `H_η` of Remark 7.9, built from an arbitrary completely multiplicative
`f` with values `±1` in place of `λ`: it has the same terms `H(n) H(2^i - n) = f(n) f(2^i - n)` at
every level `i ≠ k`, while `u_k(H_η) = η`. It is defined on all `n` (the remark needs only the odd
`n < 2^K`), and it is not claimed to be multiplicative.

For Remark 7.13 only the identity `U_k(f) = 2 Σ_{d ∈ K_k} f(d)` is formalized, from
`f(d v²) = f(d)`: the decomposition `n (2^k - n) = d v²` and the injectivity of `n ↦ d` (which the
paper proves in the ring of integers of `ℚ(√-d)`) are hypotheses; the intersection formula for the
sets `K_k` is not formalized.
-/

namespace LiouvilleCK

open Finset

variable {f : ℕ → ℤ}

/-- For odd `n ≥ 2` with `2^{i-1} < n < 2^i`, `i = log₂ n + 1`, the reflected point `2^i - n` is
positive and smaller than `n`. -/
lemma log_reflect (n : ℕ) (h : n % 2 = 1 ∧ 2 ≤ n) :
    0 < 2 ^ (Nat.log 2 n + 1) - n ∧ 2 ^ (Nat.log 2 n + 1) - n < n := by
  have h1 := Nat.pow_log_le_self 2 (show n ≠ 0 by omega)
  have h2 := Nat.lt_pow_succ_log_self (show 1 < 2 by norm_num) n
  have h3 : 0 < Nat.log 2 n := Nat.log_pos (by norm_num) h.2
  have h4 : 2 ^ Nat.log 2 n = 2 * 2 ^ (Nat.log 2 n - 1) := by
    rw [← pow_succ']; congr 1; omega
  have h5 : 2 ^ (Nat.log 2 n + 1) = 2 * 2 ^ Nat.log 2 n := by ring
  rw [Nat.succ_eq_add_one] at h2
  omega

/-- The function `H_η` of Remark 7.9 (with `f` in place of `λ`): `H = f` on `[0, 2^{k-1})`,
`H(n) = η f(2^k - n)` on `[2^{k-1}, 2^k)`, and for odd `n ≥ 2^k`, with `2^{i-1} < n < 2^i`,
`H(n) = H(2^i - n) f(2^i - n) f(n)` (the rule `H(2^i - n') = H(n') f(n') f(2^i - n')` read from the
upper point). Even `n ≥ 2^k` play no role and get `f(n)`. -/
def Hfun (f : ℕ → ℤ) (η : ℤ) (k : ℕ) (n : ℕ) : ℤ :=
  if n < 2 ^ (k - 1) then f n
  else if n < 2 ^ k then η * f (2 ^ k - n)
  else if _h : n % 2 = 1 ∧ 2 ≤ n then
    Hfun f η k (2 ^ (Nat.log 2 n + 1) - n) * f (2 ^ (Nat.log 2 n + 1) - n) * f n
  else f n
termination_by n
decreasing_by exact (log_reflect n _h).2

lemma Hfun_low {η : ℤ} {k n : ℕ} (h : n < 2 ^ (k - 1)) : Hfun f η k n = f n := by
  rw [Hfun]; simp [h]

lemma Hfun_mid {η : ℤ} {k n : ℕ} (h1 : 2 ^ (k - 1) ≤ n) (h2 : n < 2 ^ k) :
    Hfun f η k n = η * f (2 ^ k - n) := by
  rw [Hfun]; simp [not_lt.2 h1, h2]

lemma Hfun_high {η : ℤ} {k i n : ℕ} (hi : 1 ≤ i) (hk : 2 ^ k ≤ n) (hodd : n % 2 = 1)
    (h1 : 2 ^ (i - 1) < n) (h2 : n < 2 ^ i) :
    Hfun f η k n = Hfun f η k (2 ^ i - n) * f (2 ^ i - n) * f n := by
  have hlog : Nat.log 2 n = i - 1 :=
    Nat.log_eq_of_pow_le_of_lt_pow h1.le (by rw [Nat.sub_add_cancel hi]; exact h2)
  have hk1 : 2 ^ (k - 1) ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) (by omega)
  have hn2 : 2 ≤ n := by
    have : 1 ≤ 2 ^ (i - 1) := Nat.one_le_two_pow
    omega
  conv_lhs => rw [Hfun]
  rw [if_neg (by omega), if_neg (by omega), dif_pos ⟨hodd, hn2⟩, hlog, Nat.sub_add_cancel hi]

/-- `H_η` takes the values `±1` on the positive integers. -/
theorem Hfun_sign (hf : IsCMSign f) {η : ℤ} (hη : η = 1 ∨ η = -1) (k : ℕ) :
    ∀ n, 0 < n → Hfun f η k n = 1 ∨ Hfun f η k n = -1 := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro hn
    rw [Hfun]
    split_ifs with h1 h2 h3
    · exact hf.sign n hn
    · rcases hη with rfl | rfl <;> rcases hf.sign (2 ^ k - n) (by omega) with h | h <;> simp [h]
    · obtain ⟨hpos, hlt⟩ := log_reflect n h3
      rcases ih _ hlt hpos with h | h <;> rcases hf.sign _ hpos with h' | h' <;>
        rcases hf.sign n hn with h'' | h'' <;> simp [h, h', h'']
    · exact hf.sign n hn

lemma sign_sq {x : ℤ} (h : x = 1 ∨ x = -1) : x * x = 1 := by
  rcases h with rfl | rfl <;> norm_num

/-- Remark 7.9: at every level `i ≠ k` (`k ≥ 2`), `H_η(n) H_η(2^i - n) = f(n) f(2^i - n)` for odd
`n < 2^i`. -/
theorem Hfun_pair (hf : IsCMSign f) {η : ℤ} (hη : η = 1 ∨ η = -1) {k i n : ℕ} (hk : 2 ≤ k)
    (hik : i ≠ k) (hn : n < 2 ^ i) (hodd : n % 2 = 1) :
    Hfun f η k n * Hfun f η k (2 ^ i - n) = f n * f (2 ^ i - n) := by
  rcases lt_or_gt_of_ne hik with hlt | hgt
  · have hp : 2 ^ i ≤ 2 ^ (k - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    rw [Hfun_low (by omega), Hfun_low (by omega)]
  · have hi1 : 2 ^ i = 2 * 2 ^ (i - 1) := by rw [← pow_succ']; congr 1; omega
    have hi2 : 2 ^ (i - 1) = 2 * 2 ^ (i - 2) := by rw [← pow_succ']; congr 1; omega
    have hki : 2 ^ k ≤ 2 ^ (i - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    rcases lt_or_gt_of_ne (show n ≠ 2 ^ (i - 1) by omega) with hl | hg
    · -- the upper point is `m = 2^i - n`
      have hm := Hfun_high (f := f) (η := η) (k := k) (i := i) (n := 2 ^ i - n) (by omega)
        (by omega) (by omega) (by omega) (by omega)
      have e : 2 ^ i - (2 ^ i - n) = n := by omega
      rw [e] at hm
      rw [hm]
      have hs := sign_sq (Hfun_sign hf hη k n (by omega))
      calc Hfun f η k n * (Hfun f η k n * f n * f (2 ^ i - n))
          = (Hfun f η k n * Hfun f η k n) * (f n * f (2 ^ i - n)) := by ring
        _ = f n * f (2 ^ i - n) := by rw [hs, one_mul]
    · -- the upper point is `n`
      have hm := Hfun_high (f := f) (η := η) (k := k) (i := i) (n := n) (by omega)
        (by omega) hodd hg hn
      rw [hm]
      have hs := sign_sq (Hfun_sign hf hη k (2 ^ i - n) (by omega))
      calc Hfun f η k (2 ^ i - n) * f (2 ^ i - n) * f n * Hfun f η k (2 ^ i - n)
          = (Hfun f η k (2 ^ i - n) * Hfun f η k (2 ^ i - n)) * (f n * f (2 ^ i - n)) := by ring
        _ = f n * f (2 ^ i - n) := by rw [hs, one_mul]

/-- Remark 7.9: at the level `k ≥ 2`, every term is `H_η(n) H_η(2^k - n) = η`. -/
theorem Hfun_level (hf : IsCMSign f) {η : ℤ} {k n : ℕ} (hk : 2 ≤ k) (hn : n < 2 ^ k)
    (hodd : n % 2 = 1) : Hfun f η k n * Hfun f η k (2 ^ k - n) = η := by
  have hk1 : 2 ^ k = 2 * 2 ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
  have hk2 : 2 ^ (k - 1) = 2 * 2 ^ (k - 2) := by rw [← pow_succ']; congr 1; omega
  rcases lt_or_gt_of_ne (show n ≠ 2 ^ (k - 1) by omega) with hl | hg
  · rw [Hfun_low hl, Hfun_mid (by omega) (by omega)]
    have e : 2 ^ k - (2 ^ k - n) = n := by omega
    rw [e]
    have hs := hf.sq_eq_one (show 0 < n by omega)
    calc f n * (η * f n) = η * (f n * f n) := by ring
      _ = η := by rw [hs, mul_one]
  · rw [Hfun_mid hg.le hn, Hfun_low (by omega)]
    have hs := hf.sq_eq_one (show 0 < 2 ^ k - n by omega)
    calc η * f (2 ^ k - n) * f (2 ^ k - n) = η * (f (2 ^ k - n) * f (2 ^ k - n)) := by ring
      _ = η := by rw [hs, mul_one]

/-- Remark 7.9: `U_i(H_η) = U_i(f)` for every level `i ≠ k`. -/
theorem U_Hfun_other (hf : IsCMSign f) {η : ℤ} (hη : η = 1 ∨ η = -1) {k i : ℕ} (hk : 2 ≤ k)
    (hik : i ≠ k) : U (Hfun f η k) i = U f i := by
  unfold U
  apply Finset.sum_congr rfl
  intro n hn
  rw [mem_oddBelow] at hn
  exact Hfun_pair hf hη hk hik hn.1 hn.2

/-- Remark 7.9: `u_i(H_η) = u_i(f)` for `i ≠ k`. -/
theorem u_Hfun_other (hf : IsCMSign f) {η : ℤ} (hη : η = 1 ∨ η = -1) {k i : ℕ} (hk : 2 ≤ k)
    (hik : i ≠ k) : u (Hfun f η k) i = u f i := by
  unfold u; rw [U_Hfun_other hf hη hk hik]

/-- Remark 7.9: `u_k(H_η) = η`. -/
theorem u_Hfun_level (hf : IsCMSign f) {η : ℤ} {k : ℕ} (hk : 2 ≤ k) : u (Hfun f η k) k = η := by
  have hU : U (Hfun f η k) k = η * 2 ^ (k - 1) := by
    unfold U
    rw [Finset.sum_congr rfl (fun n hn => Hfun_level (η := η) hf hk (mem_oddBelow.1 hn).1
      (mem_oddBelow.1 hn).2), Finset.sum_const, nsmul_eq_mul]
    obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
    rw [card_oddBelow, Nat.add_sub_cancel]; push_cast; ring
  unfold u
  rw [hU]
  push_cast
  field_simp

/-! ## Remark 7.13: `U_k(f) = 2 Σ_{d ∈ K_k} f(d)` -/

/-- `U_k(f) = 2 Σ_{n < 2^{k-1} odd} f(n) f(2^k - n)` for `k ≥ 2` (reflection `n ↦ 2^k - n`). -/
theorem U_half (k : ℕ) (hk : 2 ≤ k) :
    U f k = 2 * ∑ n ∈ (oddBelow k).filter (· < 2 ^ (k - 1)), f n * f (2 ^ k - n) := by
  have hk1 : 2 ^ k = 2 * 2 ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
  have hk2 : 2 ^ (k - 1) = 2 * 2 ^ (k - 2) := by rw [← pow_succ']; congr 1; omega
  unfold U
  rw [← Finset.sum_filter_add_sum_filter_not (oddBelow k) (· < 2 ^ (k - 1)), two_mul]
  congr 1
  apply Finset.sum_nbij' (fun n => 2 ^ k - n) (fun n => 2 ^ k - n)
  · intro a ha
    simp only [Finset.mem_filter, mem_oddBelow] at ha ⊢
    omega
  · intro a ha
    simp only [Finset.mem_filter, mem_oddBelow] at ha ⊢
    omega
  · intro a ha
    simp only [Finset.mem_filter, mem_oddBelow] at ha
    omega
  · intro a ha
    simp only [Finset.mem_filter, mem_oddBelow] at ha
    omega
  · intro a ha
    simp only [Finset.mem_filter, mem_oddBelow] at ha
    have e : 2 ^ k - (2 ^ k - a) = a := by omega
    rw [e, mul_comm]

/-- Remark 7.13, the identity: if `n (2^k - n) = d(n) v(n)²` for the odd `n < 2^{k-1}`, then
`U_k(f) = 2 Σ_{n < 2^{k-1} odd} f(d(n))`, since `f(d v²) = f(d)`. -/
theorem U_shared (hf : IsCMSign f) (k : ℕ) (hk : 2 ≤ k) (d v : ℕ → ℕ)
    (hdv : ∀ n ∈ (oddBelow k).filter (· < 2 ^ (k - 1)), n * (2 ^ k - n) = d n * v n ^ 2) :
    U f k = 2 * ∑ n ∈ (oddBelow k).filter (· < 2 ^ (k - 1)), f (d n) := by
  rw [U_half k hk]
  congr 1
  apply Finset.sum_congr rfl
  intro n hn
  have h := hdv n hn
  simp only [Finset.mem_filter, mem_oddBelow] at hn
  have hk1 : 2 ^ (k - 1) < 2 ^ k := Nat.pow_lt_pow_right (by norm_num) (by omega)
  have hprod : 0 < n * (2 ^ k - n) := Nat.mul_pos (by omega) (by omega)
  have hv : 0 < v n := by
    rcases Nat.eq_zero_or_pos (v n) with h0 | h0
    · rw [h, h0] at hprod; simp at hprod
    · exact h0
  rw [← hf.mul, h, hf.mul, sq, hf.mul, hf.sq_eq_one hv, mul_one]

/-- Remark 7.13: with `K_k` the image of `n ↦ d(n)` and `d` injective on the odd `n < 2^{k-1}`,
`U_k(f) = 2 Σ_{d ∈ K_k} f(d)`. -/
theorem U_shared_image (hf : IsCMSign f) (k : ℕ) (hk : 2 ≤ k) (d v : ℕ → ℕ)
    (hdv : ∀ n ∈ (oddBelow k).filter (· < 2 ^ (k - 1)), n * (2 ^ k - n) = d n * v n ^ 2)
    (hinj : Set.InjOn d ((oddBelow k).filter (· < 2 ^ (k - 1)) : Set ℕ)) :
    U f k = 2 * ∑ x ∈ ((oddBelow k).filter (· < 2 ^ (k - 1))).image d, f x := by
  rw [U_shared hf k hk d v hdv, Finset.sum_image hinj]

end LiouvilleCK

import Mathlib

/-!
# Elementary core of the constant-saving argument for `Σ f(n) f(N - n)`

Everything here holds for an arbitrary completely multiplicative `f : ℕ → ℤ` with values `±1`
on the positive integers.  The analytic inputs of the paper (variance bounds of
Klurman–Mangerel–Teräväinen, Halász, Siegel, GRH) are never assumed globally: where they are
needed, they appear as explicit hypotheses of a theorem.
-/

namespace LiouvilleCK

open Finset

/-- `f` is completely multiplicative with values `±1` on the positive integers. -/
structure IsCMSign (f : ℕ → ℤ) : Prop where
  mul : ∀ a b, f (a * b) = f a * f b
  sign : ∀ n, 0 < n → f n = 1 ∨ f n = -1

variable {f : ℕ → ℤ}

lemma IsCMSign.sq_eq_one (hf : IsCMSign f) {n : ℕ} (hn : 0 < n) : f n * f n = 1 := by
  rcases hf.sign n hn with h | h <;> simp [h]

lemma IsCMSign.map_one (hf : IsCMSign f) : f 1 = 1 := by
  have h1 : f 1 = f 1 * f 1 := by simpa using hf.mul 1 1
  rw [hf.sq_eq_one one_pos] at h1
  exact h1

/-- The bad set `B_N(ε) = {0 < n < N : f(n) f(N - n) ≠ ε}`. -/
def bad (f : ℕ → ℤ) (N : ℕ) (ε : ℤ) : Finset ℕ :=
  (Finset.Ioo 0 N).filter (fun n => f n * f (N - n) ≠ ε)

/-- The correlation `R_f(N) = Σ_{0<n<N} f(n) f(N-n)`. -/
def R (f : ℕ → ℤ) (N : ℕ) : ℤ := ∑ n ∈ Finset.Ioo 0 N, f n * f (N - n)

/-! ## Lemma 2.1: `R_f(N) = ε (N - 1 - 2 |B_N(ε)|)` -/

lemma term_mem (hf : IsCMSign f) {N n : ℕ} (hn : n ∈ Finset.Ioo 0 N) :
    f n * f (N - n) = 1 ∨ f n * f (N - n) = -1 := by
  rw [Finset.mem_Ioo] at hn
  rcases hf.sign n hn.1 with h1 | h1 <;>
  rcases hf.sign (N - n) (by omega) with h2 | h2 <;> simp [h1, h2]

theorem R_eq (hf : IsCMSign f) (N : ℕ) (ε : ℤ) (hε : ε = 1 ∨ ε = -1) :
    R f N = ε * (((Finset.Ioo 0 N).card : ℤ) - 2 * (bad f N ε).card) := by
  classical
  unfold R bad
  rw [← Finset.sum_filter_add_sum_filter_not (Finset.Ioo 0 N) (fun n => f n * f (N - n) ≠ ε)]
  have hbad : ∀ n ∈ (Finset.Ioo 0 N).filter (fun n => f n * f (N - n) ≠ ε),
      f n * f (N - n) = -ε := by
    intro n hn
    rw [Finset.mem_filter] at hn
    rcases term_mem hf hn.1 with h | h <;> rcases hε with e | e <;> simp_all
  have hgood : ∀ n ∈ (Finset.Ioo 0 N).filter (fun n => ¬ f n * f (N - n) ≠ ε),
      f n * f (N - n) = ε := by
    intro n hn
    rw [Finset.mem_filter] at hn
    simpa using hn.2
  rw [Finset.sum_congr rfl hbad, Finset.sum_congr rfl hgood]
  simp only [Finset.sum_const, nsmul_eq_mul]
  have hcard := Finset.card_filter_add_card_filter_not
    (s := Finset.Ioo 0 N) (fun n => f n * f (N - n) ≠ ε)
  have : (((Finset.Ioo 0 N).filter (fun n => ¬ f n * f (N - n) ≠ ε)).card : ℤ)
      = ((Finset.Ioo 0 N).card : ℤ) - ((Finset.Ioo 0 N).filter
          (fun n => f n * f (N - n) ≠ ε)).card := by
    rw [← hcard]; push_cast; ring
  rw [this]; ring

/-! ## Lemma 2.2 (pointwise): the divisor decomposition and the tower -/

/-- For `e ∣ N` and `0 < n < N/e`, the term at `e n` for `N` equals the term at `n` for `N/e`. -/
theorem tower_term (hf : IsCMSign f) {N e n : ℕ} (he : 0 < e) (hd : e ∣ N) (hn : n < N / e) :
    f (e * n) * f (N - e * n) = f n * f (N / e - n) := by
  obtain ⟨k, rfl⟩ := hd
  have hk : e * k / e = k := Nat.mul_div_cancel_left k he
  rw [hk] at hn ⊢
  have : e * k - e * n = e * (k - n) := (Nat.mul_sub e k n).symm
  rw [this, hf.mul, hf.mul]
  have h2 := hf.sq_eq_one he
  calc f e * f n * (f e * f (k - n)) = (f e * f e) * (f n * f (k - n)) := by ring
    _ = f n * f (k - n) := by rw [h2, one_mul]

/-- `e n ∈ B_N(ε)` iff `n ∈ B_{N/e}(ε)`, for `e ∣ N`. -/
theorem tower_mem (hf : IsCMSign f) {N e n : ℕ} (he : 0 < e) (hd : e ∣ N) (ε : ℤ) :
    e * n ∈ bad f N ε ↔ n ∈ bad f (N / e) ε := by
  unfold bad
  simp only [Finset.mem_filter, Finset.mem_Ioo]
  obtain ⟨k, rfl⟩ := hd
  have hk : e * k / e = k := Nat.mul_div_cancel_left k he
  rw [hk]
  constructor
  · rintro ⟨⟨h0, h1⟩, h2⟩
    have hn0 : 0 < n := by
      rcases Nat.eq_zero_or_pos n with h | h
      · subst h; simp at h0
      · exact h
    have hnk : n < k := by
      by_contra hc; push Not at hc
      have := Nat.mul_le_mul_left e hc; omega
    refine ⟨⟨hn0, hnk⟩, ?_⟩
    have := tower_term hf he ⟨k, rfl⟩ (by rw [hk]; exact hnk)
    rw [hk] at this; rwa [this] at h2
  · rintro ⟨⟨h0, h1⟩, h2⟩
    refine ⟨⟨Nat.mul_pos he h0, Nat.mul_lt_mul_of_pos_left h1 he⟩, ?_⟩
    have := tower_term hf he ⟨k, rfl⟩ (by rw [hk]; exact h1)
    rw [hk] at this; rwa [this]

/-- The general term of the divisor decomposition: with `d = gcd(n, N)`, the term at `n`
equals the term at `n/d` for the level `N/d`. -/
theorem divisor_term (hf : IsCMSign f) {N n : ℕ} (hn : n < N) (hn0 : 0 < n) :
    f n * f (N - n) = f (n / Nat.gcd n N) * f (N / Nat.gcd n N - n / Nat.gcd n N) := by
  set d := Nat.gcd n N with hd
  have hd0 : 0 < d := Nat.gcd_pos_of_pos_left N hn0
  have hdn : d ∣ n := Nat.gcd_dvd_left n N
  have hdN : d ∣ N := Nat.gcd_dvd_right n N
  obtain ⟨a, ha⟩ := hdn
  have hlt : a < N / d := by
    obtain ⟨b, hb⟩ := hdN
    rw [hb, Nat.mul_div_cancel_left b hd0]
    rw [ha, hb] at hn
    exact Nat.lt_of_mul_lt_mul_left hn
  have := tower_term hf hd0 hdN hlt
  rw [← ha] at this
  rw [this, ha, Nat.mul_div_cancel_left a hd0]

/-! ## Lemma 2.3 (pointwise): a reflection gives the 2-dilation on units -/

/-- If `M/2 < x < M`, `k = M - x`, `m = 2x - M`, and neither `k` nor `m` is bad for `M`,
then `f(2) f(x) = f(2x - M)`. -/
theorem reflection_dilation (hf : IsCMSign f) {M x : ℕ} (ε : ℤ) (hx1 : M < 2 * x) (hx2 : x < M)
    (hk : f (M - x) * f (M - (M - x)) = ε) (hm : f (2 * x - M) * f (M - (2 * x - M)) = ε) :
    f 2 * f x = f (2 * x - M) := by
  have e1 : M - (M - x) = x := by omega
  have e2 : M - (2 * x - M) = 2 * (M - x) := by omega
  rw [e1] at hk
  rw [e2, hf.mul] at hm
  have hkpos : 0 < M - x := by omega
  have hmpos : 0 < 2 * x - M := by omega
  have sk := hf.sq_eq_one hkpos
  have sm := hf.sq_eq_one hmpos
  -- from hk: f x = ε f(M-x); from hm: f(2x-M) * f 2 * f(M-x) = ε
  have fx : f x = ε * f (M - x) := by
    calc f x = (f (M - x) * f (M - x)) * f x := by rw [sk, one_mul]
      _ = f (M - x) * (f (M - x) * f x) := by ring
      _ = f (M - x) * ε := by rw [hk]
      _ = ε * f (M - x) := by ring
  have : f (2 * x - M) = ε * (f 2 * f (M - x)) := by
    calc f (2 * x - M) = (f (2 * x - M) * (f 2 * f (M - x))) * (f 2 * f (M - x)) := by
          have h2 := hf.sq_eq_one (n := 2) two_pos
          calc f (2 * x - M) = f (2 * x - M) * ((f 2 * f 2) * (f (M - x) * f (M - x))) := by
                rw [h2, sk]; ring
            _ = _ := by ring
      _ = ε * (f 2 * f (M - x)) := by rw [hm]
  rw [this, fx]; ring

/-! ## Lemma 2.6: two reflections give a translation -/

/-- Pointwise form: if `0 < n < M' < M`, `u = M' - n`, the reflection at `M'` holds at `n` and the
reflection at `M` holds at `u`, then `f(n + (M - M')) = f(n)`. -/
theorem two_reflections (hf : IsCMSign f) {M M' n : ℕ} (ε : ℤ) (hε : ε = 1 ∨ ε = -1)
    (hn0 : 0 < n) (hn : n < M') (hMM : M' < M)
    (h1 : f n * f (M' - n) = ε) (h2 : f (M' - n) * f (M - (M' - n)) = ε) :
    f (n + (M - M')) = f n := by
  have e : M - (M' - n) = n + (M - M') := by omega
  rw [e] at h2
  have su := hf.sq_eq_one (n := M' - n) (by omega)
  have sε : ε * ε = 1 := by rcases hε with h | h <;> simp [h]
  have a : f n = ε * f (M' - n) := by
    calc f n = f n * (f (M' - n) * f (M' - n)) := by rw [su, mul_one]
      _ = (f n * f (M' - n)) * f (M' - n) := by ring
      _ = ε * f (M' - n) := by rw [h1]
  have b : f (n + (M - M')) = ε * f (M' - n) := by
    calc f (n + (M - M')) = (f (M' - n) * f (M' - n)) * f (n + (M - M')) := by rw [su, one_mul]
      _ = f (M' - n) * (f (M' - n) * f (n + (M - M'))) := by ring
      _ = f (M' - n) * ε := by rw [h2]
      _ = ε * f (M' - n) := by ring
  rw [a, b]

/-- Lemma 2.6 (counting form): the translation by `t = M - M'` fails on `[1, M')` at most
`|B_{M'}(ε)| + |B_M(ε)|` times. With `M = N/d`, `M' = N/d'` and `tower_mem`, the right side is
`|B_N(ε) ∩ dℤ| + |B_N(ε) ∩ d'ℤ|`. -/
theorem two_reflections_card (hf : IsCMSign f) {M M' : ℕ} (ε : ℤ) (hε : ε = 1 ∨ ε = -1)
    (hMM : M' < M) :
    ((Finset.Ioo 0 M').filter (fun n => f (n + (M - M')) ≠ f n)).card
      ≤ (bad f M' ε).card + (bad f M ε).card := by
  classical
  have hsub : (Finset.Ioo 0 M').filter (fun n => f (n + (M - M')) ≠ f n)
      ⊆ bad f M' ε ∪ (bad f M ε).image (fun u => M' - u) := by
    intro n hn
    rw [Finset.mem_filter, Finset.mem_Ioo] at hn
    obtain ⟨⟨hn0, hnM⟩, hne⟩ := hn
    rw [Finset.mem_union]
    by_cases h1 : f n * f (M' - n) = ε
    · right
      rw [Finset.mem_image]
      refine ⟨M' - n, ?_, by omega⟩
      unfold bad
      rw [Finset.mem_filter, Finset.mem_Ioo]
      refine ⟨⟨by omega, by omega⟩, ?_⟩
      intro h2
      exact hne (two_reflections hf ε hε hn0 hnM hMM h1 h2)
    · left
      unfold bad
      rw [Finset.mem_filter, Finset.mem_Ioo]
      exact ⟨⟨hn0, hnM⟩, h1⟩
  calc ((Finset.Ioo 0 M').filter (fun n => f (n + (M - M')) ≠ f n)).card
        ≤ (bad f M' ε ∪ (bad f M ε).image (fun u => M' - u)).card := Finset.card_le_card hsub
    _ ≤ (bad f M' ε).card + ((bad f M ε).image (fun u => M' - u)).card := Finset.card_union_le _ _
    _ ≤ (bad f M' ε).card + (bad f M ε).card := by
        have := Finset.card_image_le (s := bad f M ε) (f := fun u => M' - u)
        omega

/-- Proposition 2.9, the range condition: if `s ≤ ⌊d'/(d'-d)⌋` then `(s-1)(d'-d) ≤ d`, so every
break `n = gb + kt`, `k ≤ s - 2`, has `n < (s-1) t ≤ N/d'`. -/
theorem class_length (d d' s : ℕ) (hdd : d < d') (hs : s * (d' - d) ≤ d') :
    (s - 1) * (d' - d) ≤ d := by
  rcases Nat.eq_zero_or_pos s with h | h
  · subst h; simp
  · have : (s - 1) * (d' - d) + (d' - d) = s * (d' - d) := by
      rw [← Nat.succ_mul]; congr 1; omega
    omega

/-! ## Lemma 2.8(iv): the dichotomy arithmetic -/

/-- If `(1 - 2δ)_+² ≤ V + (g + 2δ)²` with `V ≤ 0.025` and `0 ≤ g ≤ 0.71`, then `δ > 0.0688`.
Here `V` stands for `V(χ₁)/(φ(K)s²)` (bounded by the variance theorem of Klurman–Mangerel–
Teräväinen, an explicit hypothesis) and `g` for `|ĝ(χ₁)|` (bounded by the main-term lemma or by
Parseval, an explicit hypothesis). -/
theorem dichotomy_arith (δ V g : ℝ) (hδ : 0 ≤ δ) (hV : V ≤ 0.025) (hg0 : 0 ≤ g) (hg : g ≤ 0.71)
    (h : (max (1 - 2 * δ) 0) ^ 2 ≤ V + (g + 2 * δ) ^ 2) : 0.0688 < δ := by
  by_contra hc
  push Not at hc
  have hpos : 0 ≤ 1 - 2 * δ := by linarith
  rw [max_eq_left hpos] at h
  nlinarith

/-- Lemma 2.8(ii)'s Cauchy–Schwarz step: `(Σ_b |A_b|)² ≤ φ Σ_b A_b²`. -/
theorem class_cauchy_schwarz {ι : Type*} (S : Finset ι) (A : ι → ℝ) :
    (∑ b ∈ S, |A b|) ^ 2 ≤ (S.card : ℝ) * ∑ b ∈ S, A b ^ 2 := by
  have := sq_sum_le_card_mul_sum_sq (s := S) (f := fun b => |A b|)
  simpa [sq_abs] using this

/-- Lemma 2.8(ii), lower bound for the class energy: if `Σ_b |A_b - s F_b| ≤ 2E` with `|F_b| = 1`,
then `Σ_b A_b² ≥ φ s² (1 - 2δ)²` where `δ = E/(φ s)` and `1 - 2δ ≥ 0`. -/
theorem class_energy_lower {ι : Type*} (S : Finset ι) (A F : ι → ℝ) (s E : ℝ)
    (hs : 0 < s) (hF : ∀ b ∈ S, |F b| = 1) (hE : ∑ b ∈ S, |A b - s * F b| ≤ 2 * E)
    (hpos : 0 ≤ (S.card : ℝ) * s - 2 * E) :
    ((S.card : ℝ) * s - 2 * E) ^ 2 ≤ (S.card : ℝ) * ∑ b ∈ S, A b ^ 2 := by
  have hlow : (S.card : ℝ) * s - 2 * E ≤ ∑ b ∈ S, |A b| := by
    have : ∀ b ∈ S, s - |A b - s * F b| ≤ |A b| := by
      intro b hb
      have h1 : |s * F b| = s := by rw [abs_mul, hF b hb, mul_one, abs_of_pos hs]
      have := abs_sub_abs_le_abs_sub (s * F b) (A b)
      rw [h1, abs_sub_comm] at this
      linarith
    calc (S.card : ℝ) * s - 2 * E ≤ ∑ b ∈ S, (s - |A b - s * F b|) := by
          rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]; linarith
      _ ≤ ∑ b ∈ S, |A b| := Finset.sum_le_sum this
  calc ((S.card : ℝ) * s - 2 * E) ^ 2 ≤ (∑ b ∈ S, |A b|) ^ 2 := by
        exact pow_le_pow_left₀ hpos hlow 2
    _ ≤ _ := class_cauchy_schwarz S A

/-! ## Section 3: the digit lemma (graph on rationals) -/

/-- The zoom identity (Lemma 3.3): if `bα = a + v` then `⌊j b α⌋ = j a + ⌊j v⌋`. -/
theorem zoom_floor (α v : ℝ) (a b j : ℤ) (h : (b : ℝ) * α = a + v) :
    ⌊(j * b : ℝ) * α⌋ = j * a + ⌊(j : ℝ) * v⌋ := by
  have : (j * b : ℝ) * α = ((j * a : ℤ) : ℝ) + (j : ℝ) * v := by
    push_cast; rw [mul_assoc, h]; ring
  rw [this, Int.floor_eq_iff]
  have l1 := Int.floor_le ((j : ℝ) * v)
  have l2 := Int.lt_floor_add_one ((j : ℝ) * v)
  push_cast
  constructor <;> linarith

/-- Near rationals are vertices: if `0 < α - p/q < 1/q` then `⌊q α⌋ = p`. -/
theorem near_is_lower_vertex (α : ℝ) (p : ℤ) (q : ℕ) (hq : 0 < q)
    (h1 : (p : ℝ) / q < α) (h2 : α - (p : ℝ) / q < 1 / q) : ⌊(q : ℝ) * α⌋ = p := by
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  rw [Int.floor_eq_iff]
  constructor
  · have := (div_lt_iff₀ hq').1 h1; linarith [mul_comm α (q : ℝ)]
  · have h3 : α < (p : ℝ) / q + 1 / q := by linarith
    rw [← add_div, lt_div_iff₀ hq'] at h3
    linarith [mul_comm α (q : ℝ)]

/-- The sign bookkeeping of the path lemma (Lemma 3.2): if the multipliers satisfy
`∏ hᵢ = L' ∏ kᵢ`, then `∏ f(kᵢ) f(hᵢ) = f(L')`. -/
theorem path_sign (hf : IsCMSign f) (ks hs : List ℕ) (L' : ℕ)
    (hk : ∀ k ∈ ks, 0 < k) (hprod : hs.prod = L' * ks.prod) :
    (ks.map f).prod * (hs.map f).prod = f L' := by
  have hmap : ∀ l : List ℕ, f l.prod = (l.map f).prod := by
    intro l
    induction l with
    | nil => simp [hf.map_one]
    | cons x t ih => simp [List.prod_cons, hf.mul, ih]
  have hkpos : 0 < ks.prod := List.prod_pos hk
  rw [← hmap, ← hmap, hprod, hf.mul]
  have := hf.sq_eq_one hkpos
  calc f ks.prod * (f L' * f ks.prod) = (f ks.prod * f ks.prod) * f L' := by ring
    _ = f L' := by rw [this, one_mul]

/-- The edge identity of the path lemma: with `k = m/q_L`, `h = m/q_U`,
`k (q_L, -p_L) + h (-q_U, p_U) = (m, -a) + (-m, a+1) = (0, 1)`. -/
theorem edge_vector (m a : ℤ) : (m + (-m), -a + (a + 1)) = ((0 : ℤ), (1 : ℤ)) := by
  ext <;> simp

/-! ## The assembly of Proposition 2.9 / 6.1 with the analytic inputs as hypotheses -/

/-- Abstract form of Lemma 2.8(iv) as used in Propositions 2.9, 6.1 and 6.2.  The analytic inputs
are hypotheses: `hVar` is the variance bound (Klurman–Mangerel–Teräväinen, Lemmas 4.1–4.3 of the
paper), `hMain` the main-term bound (for real characters Lemma 5.3, or Lemma 4.4 in the smooth
case and Lemmas 4.4–4.5 at prime moduli under GRH; Parseval for the others), and
`hClass` the deterministic class-sum inequality (Lemma 2.8(ii)). The conclusion is the lower bound
`|E*| > 0.0688 φ s` for the number of non-periodic units. -/
theorem nonperiodic_lower_bound (E φ s V g : ℝ) (hφ : 0 < φ) (hs : 0 < s) (hE : 0 ≤ E)
    (hVar : V ≤ 0.025 * φ * s ^ 2) (hg0 : 0 ≤ g) (hMain : g ≤ 0.71)
    (hClass : (max (1 - 2 * (E / (φ * s))) 0) ^ 2 ≤ V / (φ * s ^ 2) + (g + 2 * (E / (φ * s))) ^ 2) :
    0.0688 * φ * s < E := by
  have hφs : 0 < φ * s := mul_pos hφ hs
  have hV' : V / (φ * s ^ 2) ≤ 0.025 := by
    rw [div_le_iff₀ (by positivity)]; linarith
  have hδ : 0 ≤ E / (φ * s) := div_nonneg hE hφs.le
  have := dichotomy_arith (E / (φ * s)) (V / (φ * s ^ 2)) g hδ hV' hg0 hMain hClass
  rw [lt_div_iff₀ hφs] at this
  linarith

/-- Proposition 6.1, covering arithmetic: the non-periodic units (`> 0.0688 φ s`, from
`nonperiodic_lower_bound`) are covered by the dilation defects `Σ_q |E*_q|` and an uncovered part
`≤ 0.03 φ s + 0.005 φ s` (Lemma 2.5 with condition (C) and the size condition, as hypotheses). -/
theorem covering_arith (E sumEq φ s : ℝ) (hE : 0.0688 * φ * s < E)
    (hcov : E ≤ sumEq + 0.03 * φ * s + 0.005 * φ * s) : 0.0338 * φ * s < sumEq := by
  linarith

/-- Proposition 6.1, the 2-chain step: if `c₁ ≤ e_q ≤ 2 A₀ e₂ + c₁/4` (Lemma 2.4 with the window
count `≤ c₁/8`, as hypothesis) then `e₂ ≥ c₁/(4A₀)`. -/
theorem chain_arith (c₁ A₀ e_q e₂ : ℝ) (hA : 0 < A₀) (hc : 0 ≤ c₁) (h1 : c₁ ≤ e_q)
    (h2 : e_q ≤ 2 * A₀ * e₂ + c₁ / 4) : c₁ / (4 * A₀) ≤ e₂ := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

/-! ## Further elementary steps -/

/-- The index bound of the connection lemma (Lemma 3.4), defined by its recurrence:
`T(1) = 1`, `T(b) = max((b-1)(b-2), b T(b-1))` for `b ≥ 2` (written here for `b + 2`). -/
def digitT : ℕ → ℕ
  | 0 => 1
  | 1 => 1
  | (b + 2) => max ((b + 1) * b) ((b + 2) * digitT (b + 1))

/-- The recurrence of the connection lemma gives exactly `T(b) = b!`; in particular the zoom step
`b T(b-1)` is recorded by the recurrence. -/
theorem digitT_eq_factorial : ∀ b : ℕ, digitT b = b.factorial
  | 0 => rfl
  | 1 => rfl
  | (b + 2) => by
    rw [digitT, digitT_eq_factorial (b + 1), Nat.factorial_succ (b + 1)]
    apply max_eq_right
    have h1 : b + 1 ≤ (b + 1).factorial := Nat.self_le_factorial (b + 1)
    calc (b + 1) * b ≤ (b + 2) * (b + 1) := by nlinarith
      _ ≤ (b + 2) * (b + 1).factorial := Nat.mul_le_mul_left _ h1

/-- The value at `b = 3` (the configuration `x = 1/3`, `α ∈ (1/3, 1/2)`): `T(3) = 6`, so the
edges of index `6` (joining `1/3` and `1/2`) and `2` (joining `1/2` and `0`) are admitted. -/
theorem digitT_three : digitT 3 = 6 := by decide

/-- Last range of the variance lemma: if `q` has at most `k` prime factors in the range, each
with reciprocal `≤ y`, and `k y ≤ 1/2`, then the factor `∏ (1 - 1/p)^{-1}` over them is at most
`2`; in the form `1 ≤ 2 (1 - y)^k`. -/
theorem last_range_factor (y : ℝ) (k : ℕ) (hy0 : 0 ≤ y) (hky : (k : ℝ) * y ≤ 1 / 2) :
    1 ≤ 2 * (1 - y) ^ k := by
  rcases Nat.eq_zero_or_pos k with hk | hk
  · subst hk; norm_num
  · have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
    have hy : y ≤ 1 / 2 := by nlinarith
    have hb := one_add_mul_le_pow (show (-2 : ℝ) ≤ -y by linarith) k
    have : (1 : ℝ) + (k : ℝ) * (-y) = 1 - k * y := by ring
    rw [this, ← sub_eq_add_neg] at hb
    linarith

/-- Euler factors in the mean value of `λψ` (Lemma 4.4): with `f = f(p) ∈ {-1, 0, 1}` and a prime
`p > 1`, the factor `(1 - 1/p) / (1 - f/p)` lies in `[0, 1]`, and for `f = -1` (the primes
`p ≡ 1` modulo the modulus of `ψ`) it is at most `1 - 1/p`. -/
theorem euler_factor_bound (p f : ℝ) (hp : 1 < p) (hf : f = -1 ∨ f = 0 ∨ f = 1) :
    0 ≤ (1 - 1 / p) / (1 - f / p) ∧ (1 - 1 / p) / (1 - f / p) ≤ 1 ∧
      (f = -1 → (1 - 1 / p) / (1 - f / p) ≤ 1 - 1 / p) := by
  have hp0 : 0 < p := by linarith
  have hinv : 1 / p < 1 := by rw [div_lt_one hp0]; exact hp
  have hinv0 : 0 < 1 / p := by positivity
  have hfp : f / p = f * (1 / p) := by ring
  rcases hf with h | h | h
  · subst h
    have hd : 0 < 1 - (-1) / p := by rw [neg_div]; linarith
    refine ⟨div_nonneg (by linarith) hd.le, ?_, fun _ => ?_⟩
    · rw [div_le_one hd, neg_div]; linarith
    · rw [div_le_iff₀ hd, neg_div]; nlinarith
  · subst h
    simp only [zero_div, sub_zero, div_one]
    exact ⟨by linarith, by linarith, fun h => absurd h (by norm_num)⟩
  · subst h
    have hd : 0 < 1 - 1 / p := by linarith
    refine ⟨by rw [div_self hd.ne']; norm_num, by rw [div_self hd.ne'], fun h => absurd h (by norm_num)⟩

end LiouvilleCK

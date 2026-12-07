# Lean 4 companion: elementary core of `P14-liouville-self-correlation.tex`

A standalone Lean 4 / mathlib project (toolchain `leanprover/lean4:v4.33.1`, mathlib `v4.33.1`). From this
directory:

```text
lake exe cache get
lake build
lake env lean Axioms.lean
```

The first command fetches mathlib's prebuilt library, the second elaborates `LiouvilleCK/Basic.lean`,
`LiouvilleCK/Family.lean`, `LiouvilleCK/Multiplicity.lean`, `LiouvilleCK/SignPairs.lean`, `LiouvilleCK/Divisor.lean`,
`LiouvilleCK/Levels.lean` and `LiouvilleCK/LevelRemarks.lean`, and the third prints the `#print axioms` block
that `axioms.txt` stores. No `sorry`; only the standard axioms `propext`, `Classical.choice`, `Quot.sound` occur.
Statement numbers below are those of the paper.

`f : ℕ → ℤ` is any completely multiplicative function with values ±1 on positive integers
(`IsCMSign`). No analytic statement is assumed as an axiom: where an analytic input is needed it is
an explicit hypothesis of the theorem.

| Lean name | paper | status |
|---|---|---|
| `R_eq` | Lemma 2.1, the signed identity `R_f(N) = ε(N − 1 − 2 #B_N(ε))` | full for the signed identity; the second statement (the modulus of `R_f(N)` equals `N − 1 − 2 min_ε #B_N(ε)`) follows from it and is not a separate declaration |
| `tower_term`, `tower_mem`, `divisor_term` | Lemma 2.2 (pointwise bijection; tower `B_N ∩ eℤ = e·B_{N/e}`) | full (pointwise; the disjoint-union cardinality sum is not formalized) |
| `reflection_dilation` | Lemma 2.3 (pointwise step) | full |
| `two_reflections`, `two_reflections_card` | Lemma 2.6 | full (counting form, levels `M = N/d`, `M' = N/d'`) |
| `class_length` | Prop. 2.9, range condition `(s−1)(d′−d) ≤ d` | full |
| `class_cauchy_schwarz`, `class_energy_lower` | Lemma 2.8(ii), lower bound for the class energy | full (real form; the character expansion (i) is not formalized) |
| `dichotomy_arith` | Lemma 2.8(iv) arithmetic `δ > 0.0688` | full |
| `nonperiodic_lower_bound` | Lemma 2.8(iv) as used in Props. 2.9, 6.1, 6.2 | hypotheses: variance bound (KMT; Lemmas 4.1–4.3 and (3)), main-term bound (Lemma 5.3, or Lemma 4.4 / Lemmas 4.4–4.5 in the smooth / GRH-prime cases; Parseval), class-sum inequality |
| `covering_arith`, `chain_arith` | Prop. 6.1 arithmetic | hypotheses: covering bound (Lemma 2.5 + (C)), 2-chain bound (Lemma 2.4) |
| `zoom_floor`, `near_is_lower_vertex`, `edge_vector`, `path_sign` | Lemmas 3.2–3.3 (digit lemma ingredients) | full for these steps; the induction of Lemma 3.4 and the Farey-interval count of Theorem 3.1 are not formalized |
| `digitT`, `digitT_eq_factorial`, `digitT_three` | Lemma 3.4 index bound: the recurrence `T(1)=1`, `T(b)=max((b−1)(b−2), b·T(b−1))` equals `b!` (the bound now stated in Lemma 3.4); `T(3)=6` | full |
| `last_range_factor` | Lemma 4.3, last range: `≤ k` prime factors with `1/p ≤ y`, `k y ≤ 1/2` ⇒ `∏(1−1/p)^{−1} ≤ 2` (Bernoulli) | full |
| `euler_factor_bound` | Lemma 4.4 (mean value of `λψ`): each Euler factor `(1−1/p)/(1−f(p)/p)` lies in `[0,1]` and is `≤ 1−1/p` when `f(p) = −1` | full (the mean value theorem of Wirsing and Dirichlet's divergence are not formalized) |
| `card_bad_div_le`, `R_div_le` | Corollary 6.6, equation (7): `\|B_{N/h}(ε)\| ≤ \|B_N(ε)\|` and `\|R_f(N)\| ≤ N − N/h + \|R_f(N/h)\|` for every divisor `h` of `N` | full |
| `skip_arith` | Corollary 6.6, last step: `\|R(N/h)\| ≤ (1 − c)N/h` ⇒ `N − N/h + \|R(N/h)\| ≤ (1 − c/h)N` | full; the bound for `R(N/h)` (Propositions 6.1–6.2 with Lemma 6.5) is a hypothesis |
| `oddBelow`, `U`, `u`, `D`, `badOdd`, `R_rec`, `R_two_pow` | Section 7.1: `U_k(f)`, `u_k = U_k/2^{k−1}`, `D_k = 1 − \|u_k\|`, `B*_{2^k}(ε)`; equation (9) `R_f(2^k) = R_f(2^{k−1}) + 2^{k−1}u_k(f)`, iterated: `R_f(2^k) = Σ_{i≤k} U_i(f)` | full |
| `U_eq`, `card_badOdd`, `abs_u_le_one`, `D_nonneg`, `badOdd_half` | equation (8) `\|B*_{2^j}(ε)\| = 2^{j−2}(1 − εu_j)`; `\|u_k\| ≤ 1`; each half of `B*_{2^j}(ε)` under `n ↦ 2^j − n` holds half of it | full |
| `oddtower_step`, `oddtower_sum` | Lemma 7.5: off `B*_{2^j}(ε)` and `B*_{2^{j−1}}(ε)`, `f(2^{j−1} + v) = f(v)`; and `Σ_j 2^{k−j}·2^{j−3}((1 − εu_j) + (1 − εu_{j−1})) ≤ 2^{k−2} Σ_{k−J≤i≤k}(1 − εu_i)` | the pointwise step and the summation; the reduction of `n` modulo `2^j` level by level and the count of the sets `T_j` are not formalized |
| `rawwindow_arith` | Lemma 7.6, the real step: `(1 − 2δ)_+² ≤ A` and `2δ ≤ W` ⇒ `W ≥ 1 − √A` | full for this step; Lemma 2.8(ii) and Lemma 7.5 enter as hypotheses |
| `sqrt_window_bound`, `levelsign_variance_identity`, `levelsign_poly`, `levelsign_h_bound`, `levelsign_h_value`, `levelsign_real_case` | Theorem 7.2, arithmetic: `1 − √0.05 > 0.776`; `p(X₊ − c)² + (1 − p)(X₋ + c)² = p(1 − p)(X₊ + X₋)²`; `γ + (0.025(1 − γ)/(1 + γ))^{1/2} < 0.7752` on all of `0 ≤ γ ≤ 0.71`, and its value at `0.71`; from `\|2p − 1\| ≤ 0.71`, `X_± ≤ 1` and `p(1 − p)(X₊ + X₋)² ≤ 0.025`: `pX₊ + (1 − p)X₋ < 0.7752`, i.e. `2δ > 0.2248` | full for these steps; the variance bound (Lemma 4.1) and the reduction to the two group means are not formalized |
| `three_levels_identity` | Lemma 7.7, the identity: the four brackets have product `1` (only `f(3)² = 1` is used) | full |
| `three_levels_count`, `three_levels`, `three_levels_D` | Lemma 7.7, the counting: every odd `m < 2^i/3` lies in one of the four bad sets; for signs with `ε_{i+1}ε_{i+2} = −1`, `9(1 − ε_iu_i) + 6(1 − ε_{i+1}u_{i+1}) + 12(1 − ε_{i+2}u_{i+2}) ≥ 4 − 12·2^{−i}`; hence `9D_i + 6D_{i+1} + 12D_{i+2} ≥ 4 − 12·2^{−i}` if `u_{i+1}u_{i+2} < 0` (`i ≥ 2`) | full |
| `window_dichotomy`, `window_of_levelsign` | Theorem 7.3 from Theorem 7.2 and Lemma 7.7 (`k = b + J + 1`, `b ≥ 4`): a sign change in the window forces a window sum `≥ 1/3 − 2^{−b}`, otherwise `u_{k−J}, …, u_k` have a common sign; so Theorem 7.2 at `k` for both signs gives `Σ_{k−J−1≤i≤k} D_i ≥ 0.2248` or alternative (b) | full; Theorem 7.2 is a hypothesis |
| `levels_window`, `levels_R_bound` | Corollary 7.4 (i) and (iii) from (ii): if `Σ_{k−J≤i≤k}(1 − εu_i) ≥ 0.776` for both signs, then `Σ_{k−J−1≤i≤k} D_i ≥ 1/3 − 2^{J+1−k}` and `\|R_f(2^k)\| ≤ (1 − 0.388·2^{−J})2^k` | full; (ii) is a hypothesis |
| `levels_energy_arith`, `levels_constants` | Corollary 7.4(ii), arithmetic: `V + S²/φ ≤ (0.025 + 0.15²)φs² ≤ 0.05φs²`; the constants `(4 − 12/16)/12 = 13/48 = 1/3 − 1/16 > 0.2248` and `0.776/2 = 0.388` | full |
| `Hfun`, `Hfun_sign`, `Hfun_pair`, `Hfun_level`, `U_Hfun_other`, `u_Hfun_other`, `u_Hfun_level` | Remark 7.9: the construction `H_η` (any completely multiplicative `f = ±1` in place of `λ`, `k ≥ 2`); `H_η = ±1`; `H_η(n)H_η(2^i − n) = f(n)f(2^i − n)` for odd `n < 2^i` at every level `i ≠ k`, so `u_i(H_η) = u_i(f)`; and `u_k(H_η) = η` | full |
| `U_half`, `U_shared`, `U_shared_image` | Remark 7.13: `U_k(f) = 2 Σ_{n<2^{k−1} odd} f(n)f(2^k − n)`, and `U_k(f) = 2 Σ_{d∈K_k} f(d)` from `f(dv²) = f(d)` | the identity only: the decomposition `n(2^k − n) = dv²` and the injectivity of `n ↦ d` are hypotheses; the intersection formula for `K_j ∩ K_k` is not formalized |
| `class_split` | Lemma 10.4, class splitting `R(mQ) − R(m) = Σ_{t<m} Σ_{0<a<Q} f(tQ+a) f((Q−a)+(m−1−t)Q)` | full (Bessel, Parseval and the identity with `Γ(h)` are not formalized) |
| `reflect_pair_le` | Lemma 10.4, Cauchy–Schwarz step `Σ_{0<a<Q} u_a u_{Q−a} ≤ Σ_{a<Q} u_a²` (applied with `u_a` the modulus of `U_a(θ)`) | full |
| `markov_count`, `family_gap`, `family_count_arith` | Corollary 10.5(i): Markov count, the gap: `R(mQ) − R(m)` has modulus `≥ ε²MQ/2` for bad `m > εM`, and `(ε⁵/8)M³Q²/(ε²MQ/2)² = εM/2` | full; the input `Σ_m (R(mQ) − R(m))² ≤ ε⁵M³Q²/8` (Lemma 10.4 + Theorems 10.1–10.3) is a hypothesis |
| `family_count` | Corollary 10.5(i), assembled: `Σ_{1≤m≤M} (R(mQ) − R(m))² ≤ (ε⁵/8)M³Q²`, `R(m)` of modulus `≤ m`, `Q ≥ 2/ε²` ⇒ at most `(3/2)εM` of the `m ≤ M` have `R(mQ)` of modulus `> εmQ` | full; the sum bound (Lemma 10.4 + Theorems 10.1–10.3) is a hypothesis |
| `reflectAt`, `reflectAt_term`, `R_reflectAt`, `reflectAt_eq_of_ge`, `reflectAt_eq_of_two_mul_le`, `reflectAt_sign` | Proposition 10.13: the function `g`, `g(n)g(Q−n) = 1`, `R_g(Q) = Q − 1`, `g = f` on `[Q, ∞)` and on `[0, Q/2]` (so only the term `t = 0` of each class modulo `Q` changes), `g = ±1` | full (parts (ii), (iii), which bound twisted variances, are not formalized) |
| `choose_split`, `sum_choose_split` | Lemma 11.2, the bound `C(ω, r) ≤ C(r + i − 1, r) + C(r + i, r) C(ω, r + i)`, pointwise and summed over a finite set `E` | full |
| `choose_factorials` | Lemma 11.2, `C(r + i, r) r! i! = (r + i)!` | full |
| `omegaS`, `sum_choose_omegaS` | Lemma 11.2, counting step: `Σ_{1 ≤ n ≤ M} C(ω_S(n), j) = Σ_{T ⊆ S, \|T\| = j} ⌊M / ∏_{p ∈ T} p⌋` for a finite set `S` of primes | full (the bound `Σ_T ∏_{p ∈ T} 1/p ≤ ℓ^j / j!` is not formalized) |
| `sum_reflect`, `pair_term`, `sign_pair_count` | Corollaries 1.2 and 1.8, the identity `4A_{σ,τ}(N) = (N − 1) + (σ + τ) Σ_{0<n<N} f(n) + στ R_f(N)` | full (the prime number theorem and Theorems 1.1, 1.7 are not formalized) |

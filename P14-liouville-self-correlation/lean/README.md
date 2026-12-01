# Lean 4 companion: elementary core of `P14-liouville-self-correlation.tex`

A standalone Lean 4 / mathlib project (toolchain `leanprover/lean4:v4.33.1`, mathlib `v4.33.1`). From this
directory:

```text
lake exe cache get
lake build
lake env lean Axioms.lean
```

The first command fetches mathlib's prebuilt library, the second elaborates `LiouvilleCK/Basic.lean`,
`LiouvilleCK/Family.lean`, `LiouvilleCK/Multiplicity.lean` and `LiouvilleCK/SignPairs.lean`, and the third prints the `#print axioms` block
that `axioms.txt` stores. No `sorry`; only the standard axioms `propext`, `Classical.choice`, `Quot.sound` occur.
Statement numbers below are those of the paper.

`f : ℕ → ℤ` is any completely multiplicative function with values ±1 on positive integers
(`IsCMSign`). No analytic statement is assumed as an axiom: where an analytic input is needed it is
an explicit hypothesis of the theorem.

| Lean name | paper | status |
|---|---|---|
| `R_eq` | Lemma 2.1 | full |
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
| `class_split` | Lemma 10.4, class splitting `R(mQ) − R(m) = Σ_{t<m} Σ_{0<a<Q} f(tQ+a) f((Q−a)+(m−1−t)Q)` | full (Bessel, Parseval and the identity with `Γ(h)` are not formalized) |
| `reflect_pair_le` | Lemma 10.4, Cauchy–Schwarz step `Σ_{0<a<Q} u_a u_{Q−a} ≤ Σ_{a<Q} u_a²` (applied with `u_a` the modulus of `U_a(θ)`) | full |
| `markov_count`, `family_gap`, `family_count_arith` | Corollary 10.5(i): Markov count, the gap: `R(mQ) − R(m)` has modulus `≥ ε²MQ/2` for bad `m > εM`, and `(ε⁵/8)M³Q²/(ε²MQ/2)² = εM/2` | full; the input `Σ_m (R(mQ) − R(m))² ≤ ε⁵M³Q²/8` (Lemma 10.4 + Theorems 10.1–10.3) is a hypothesis |
| `family_count` | Corollary 10.5(i), assembled: `Σ_{1≤m≤M} (R(mQ) − R(m))² ≤ (ε⁵/8)M³Q²`, `R(m)` of modulus `≤ m`, `Q ≥ 2/ε²` ⇒ at most `(3/2)εM` of the `m ≤ M` have `R(mQ)` of modulus `> εmQ` | full; the sum bound (Lemma 10.4 + Theorems 10.1–10.3) is a hypothesis |
| `reflectAt`, `reflectAt_term`, `R_reflectAt`, `reflectAt_eq_of_ge`, `reflectAt_eq_of_two_mul_le`, `reflectAt_sign` | Proposition 10.13: the function `g`, `g(n)g(Q−n) = 1`, `R_g(Q) = Q − 1`, `g = f` on `[Q, ∞)` and on `[0, Q/2]` (so only the term `t = 0` of each class modulo `Q` changes), `g = ±1` | full (parts (ii), (iii), which bound twisted variances, are not formalized) |
| `choose_split`, `sum_choose_split` | Lemma 11.2, the bound `C(ω, r) ≤ C(r + i − 1, r) + C(r + i, r) C(ω, r + i)`, pointwise and summed over a finite set `E` | full |
| `choose_factorials` | Lemma 11.2, `C(r + i, r) r! i! = (r + i)!` | full |
| `omegaS`, `sum_choose_omegaS` | Lemma 11.2, counting step: `Σ_{1 ≤ n ≤ M} C(ω_S(n), j) = Σ_{T ⊆ S, \|T\| = j} ⌊M / ∏_{p ∈ T} p⌋` for a finite set `S` of primes | full (the bound `Σ_T ∏_{p ∈ T} 1/p ≤ ℓ^j / j!` is not formalized) |
| `sum_reflect`, `pair_term`, `sign_pair_count` | Corollaries 1.2 and 1.8, the identity `4A_{σ,τ}(N) = (N − 1) + (σ + τ) Σ_{0<n<N} f(n) + στ R_f(N)` | full (the prime number theorem and Theorems 1.1, 1.7 are not formalized) |

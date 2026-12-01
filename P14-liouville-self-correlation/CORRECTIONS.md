# Corrections and additions

## 2026-12-01, after release tag `P14-v1`

- **Added Corollary 1.8** (after Theorem 1.7): assuming GRH, each of the four sign pairs
  `(λ(n), λ(N − n)) = (σ, τ)` occurs at least `(c/4 − o(1)) N (log N)^{-2} (log log N)^{-B}` times for every large `N`,
  with `c, B` as in Theorem 1.7. The proof is two lines: the identity in the proof of Corollary 1.2, the prime number
  theorem, and Theorem 1.7. No other statement or number changes; Theorems and Corollaries 1.1–1.7 and Sections 2–11
  keep their numbering.
- **Lean:** new file `lean/LiouvilleCK/SignPairs.lean` formalizes the identity
  `4A_{σ,τ}(N) = (N − 1) + (σ + τ) Σ_{0<n<N} f(n) + στ R_f(N)` behind Corollaries 1.2 and 1.8
  (`sign_pair_count`, with `sum_reflect` and `pair_term`). `lean/axioms.txt` gains three lines; standard axioms only.

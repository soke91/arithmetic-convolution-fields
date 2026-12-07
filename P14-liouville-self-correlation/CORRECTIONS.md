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

## 2026-12-07, release `P14-v2`, revision after `P14-v1`

The manuscript grows from 36 to 44 pages. Nothing is removed, no earlier statement is weakened, and no constant of an
earlier statement changes.

- **Added Lemma 6.5 and Corollary 6.6** (after Remark 6.4). Lemma 6.5: the variance bound of Lemma 4.3, and with it (3),
  holds with `Λ*_s(q)` in place of `Λ_s(q)`, where `Λ*_s(m)` omits the sieve factors `σ_j(m; s)` of any set of
  pairwise non-consecutive indices `j ≥ 2`. Corollary 6.6: if `N ∈ (x/2, x]` is divisible by no element of a union of
  `⌈log₂ H⌉ + 1` sets of the type `E_x`, and `h ≤ H` divides `N` with `Λ*_{s_0}(m_h) ≤ η_0` for the odd part `m_h` of
  `N/h`, then `|R(N)| ≤ (1 − c/h) N`. For `H = 1` this contains Theorem 1.4(ii). A paragraph after the proof gives
  integers `N = 2Dpp′` to which Theorem 1.4 does not apply and Corollary 6.6 does.
- **Added Section 7.1, "Windows of levels at powers of two".** With `u_k = 2^{1−k} Σ_{n<2^k odd} λ(n) λ(2^k − n)`, so
  that `R(2^k) = R(2^{k−1}) + 2^{k−1} u_k` (equation (9)), and `D_k = 1 − |u_k|`:
  - Theorem 7.2: for every completely multiplicative `f: ℕ → {±1}`, each sign `ε` and large `k`, either
    `Σ_{k−J_*≤i≤k} (1 − ε u_i(f)) ≥ 0.2248`, or `|ĝ_f(ψ; 2^{k−J_*})| > 0.71` for a real character `ψ` modulo 8;
  - Theorem 7.3: the same alternative with `Σ_{k−J_*−1≤i≤k} D_i(f) ≥ 0.2248`;
  - Corollary 7.4: for `λ`, `Σ_{k−J_*−1≤i≤k} (1 − |u_i|) ≥ 1/3 − 2^{J_*+1−k}`,
    `Σ_{k−J_*≤i≤k} (1 − ε u_i) ≥ 0.776` for both signs, `|R(2^k)| ≤ (1 − 0.388 · 2^{−J_*}) 2^k`, and the resulting
    bounds for the lower density of the levels with `|u_j|` away from 1;
  - Lemmas 7.5–7.7: the 2-adic tower of Lemma 2.7 for odd integers with the defects of the single levels, a window
    bound from the class energy, and an identity linking three consecutive levels, which gives
    `9D_i + 6D_{i+1} + 12D_{i+2} ≥ 4 − 12 · 2^{−i}` when `u_{i+1} u_{i+2} < 0`;
  - Remarks 7.8–7.13: two averaged statements that follow from Matomäki–Radziwiłł–Tao and from Tian (two new
    references), explicit functions (`H_η`, `G`, the reflected `g`, `F_{−4}`) showing what the inputs used here cannot
    give, and `U_k(f)` written as a sum over the squarefree parts of `n(2^k − n)`.
- **Abstract and introduction:** one sentence in the abstract and one paragraph after Corollary 1.2 state Corollary
  7.4(i) and its extension to `f`; one sentence after Theorem 1.4 points to Corollary 6.6.
- **Section 7** is retitled "Smooth N" (it was "Smooth N: proof of Theorem 1.1"); the proof of Theorem 1.1 and Remark
  7.1 are unchanged. In Remark 6.4, "Indeed" became "To see this".
- **Numbering:** Theorems and Corollaries 1.1–1.8, every numbered statement of Sections 2–5 and 8–11, Propositions
  6.1–6.2, Corollary 6.3, Remarks 6.4 and 7.1, and equations (1)–(5) keep their numbers. The new equations are (6)–(9);
  the former equations (6) and (7) of Section 10 are now (10) and (11).
- **Lean:** three new files; no earlier Lean file changed. `lean/LiouvilleCK/Divisor.lean`: equation (7) of
  Corollary 6.6, `|R_f(N)| ≤ N − N/h + |R_f(N/h)|` for `h | N` (`R_div_le`). `lean/LiouvilleCK/Levels.lean`: `U_k`,
  `u_k`, `D_k`, equations (8) and (9), the identity and the inequality of Lemma 7.7 (`three_levels_identity`,
  `three_levels_D`), the window arguments that give Theorem 7.3 from Theorem 7.2 and Corollary 7.4(i), (iii) from (ii)
  (`window_of_levelsign`, `levels_window`, `levels_R_bound`; Theorem 7.2 and Corollary 7.4(ii) enter as hypotheses), the
  pointwise step and the summation of Lemma 7.5, the real step of Lemma 7.6, and the arithmetic of Theorem 7.2 and
  Corollary 7.4 (`levelsign_real_case`, `levelsign_h_bound`, `sqrt_window_bound`, `levels_energy_arith`,
  `levels_constants`). `lean/LiouvilleCK/LevelRemarks.lean`: the function `H_η` of Remark 7.9 with
  `u_i(H_η) = u_i(f)` for `i ≠ k` and `u_k(H_η) = η`, and the identity `U_k(f) = 2 Σ_{d∈K_k} f(d)` of Remark 7.13 (the
  decomposition `n(2^k − n) = dv²` and the injectivity of `n ↦ d` are hypotheses). `lean/axioms.txt` gains 38 lines;
  standard axioms only.

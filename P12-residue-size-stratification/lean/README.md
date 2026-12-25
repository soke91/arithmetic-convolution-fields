# Lean 4 companion: the exact finite steps of `P12-residue-size-stratification.tex`

A standalone Lean 4 / mathlib project (toolchain `leanprover/lean4:v4.33.1`, mathlib `v4.33.1`), one
file, `ResidueSizeStratification.lean`. From this directory:

```text
lake exe cache get
lake env lean ResidueSizeStratification.lean
```

The first command fetches mathlib's prebuilt library; the second elaborates the file and prints the
`#print axioms` block at its end (174 theorems), which `axioms.txt` stores below its header. A clean run
reports no errors and no warnings. No `sorry`; no `axiom` is declared; every axiom set in `axioms.txt` is
mathlib's standard `[propext, Classical.choice, Quot.sound]` or, for six lemmas on Lucas numbers,
`[propext, Quot.sound]`, and a `sorryAx` in any entry would mean that statement is not proved. The finite checks of the `K = 5` certificate (`trig_checks`, `geom_checks`,
`axis_checks`, `edge_checks`) are exact rational computations evaluated by the kernel with
`decide +kernel`, which adds no axiom; `native_decide` is not used.

Statement numbers below are those of the paper. No analytic statement is an axiom: where a theorem needs
an analytic or computational input, the input is a field of a hypothesis structure, and the conclusion of
each reduction is an abstract `Prop` field.

## The file's letters and the paper's theorems

The file labels its six reductions (A)–(F). These letters are the file's own:

| in the file | in the paper |
|---|---|
| Result A, `GoldbachLinnikK7` | Theorem A (seven powers of two), Section 12 |
| Result B, `TwoPrimesSixLucas` | Theorem B (six Lucas numbers), Section 16 |
| Result C, `RomanovClassCap` | Theorem 9.5, the averaged form of Theorem C |
| Result D, `WeightedK6`, `OneSidedK6` | Remark 14.2 (six powers by the weighted scheme with a 72-sided polygon); no theorem of the paper depends on it |
| Result E, `GoldbachLinnikK6` | Theorem D (six powers of two), Section 14 |
| Result F, `GoldbachLinnikK5` | Theorem E (five powers of two), Section 15 |

## The data

`cUp i` (`i = 0, …, 19`) is the upper endpoint of the enclosure of `C₁(α_i; P_i)` at `α_i = (i+1)/20`
(Table 1, Proposition 10.2), rounded up at the twelfth decimal; `cCl1` is the upper endpoint at
`α₁ = 183/200` (Proposition 10.2), a binary64 number taken exactly. They equal the values in
`../results/profile_certificate.json`. The interval computation is not part of the formalization, and
the inequality `C₁(α_i) ≤ cUp i` enters every reduction as a hypothesis (`certified`).

For Theorem E the file takes as rational data: the coefficients `c₂, …, c₅` and the constant `q` of
Lemma 15.10; the 33 thresholds `c_k` of the polygon (Table 3; `hS5` in the file); the three sums
`Σ_{d ≤ 4000} f(d) P_d(l)` (`l = 2, 3, 4`; each term rounded up at `10⁻³⁰`) and the tail bound
`R₀^↑ − Σ_{d ≤ 4000} f(d)/ε(d)` of the proof of Theorem E; and the four rounded square roots `γ̂_K`. The
coefficients, thresholds, sums and tail equal the values in `../results/k5_certificate.json`, and the
exact value of `V̂` proved in the file is the one stored there. The certificate of Lemma 15.10 is proved
in the file from the coefficients and the thresholds.

For Remark 14.2 the file takes as rational data (binary64 values, exact as rationals): eight computed
singular-series heads `Σ_{m ≤ 20000} f(m) P_m(i, j)` and the head of `R₀`; the 37 directions
`θ_k ≈ kπ/36` and supports `ĥ_k` of the polygon; the starting radius of the cell search; two weights `W`
and three certificate polynomials. The programs that produce these are not in `../code/`; their outputs
enter as hypotheses or as data.

## Formalized

| paper | what is proved | Lean names |
|---|---|---|
| (3), Lemma 9.1 | the weights `α_i² − α_{i−1}² = (2i−1)/400` are nonnegative and sum to `1` | `wA_eq`, `wA_nonneg`, `sum_wA` |
| Propositions 1.2, 10.2 | `Σ cUp i (α_i² − α_{i−1}²) ∈ (6.645021, 6.645022]`, and the average of any constants below `cUp` is at most `6.645022` | `cbarUp_le`, `cbarUp_gt`, `stratified_average_le` |
| Proposition 1.2 | the endpoint at `α = 1` is at most `6.784973` | `cUp_one_le`, `class_cap_alpha_one` |
| Proposition 10.2 | `cCl1 α₁² + cUp(1)(1 − α₁²) ∈ (6.749475, 6.749476]`, and the same bound for any constants below the two endpoints | `cbarClUp_le`, `cbarClUp_gt`, `classical_average_le`, `grid_shells` |
| proofs of Theorems A, D, E | `log 2 ≤ 0.6931471806`; `log 2 ∈ [0.69314718055, 0.69314718056]`; `log 2 ≤ 390207173010335/2⁴⁹`, the binary64 number above `log 2` (partial sums of `−log(1 − x)` at `x = 1/2`) | `log_two_le`, `log_two_le'`, `log_two_ge'`, `log2Up'_le`, `log_two_le_ln2Hi5`, `ln2Hi5_le` |
| proof of Theorem A | `(A(4) + C̄₂′c₁⁶)(A(3) + C̄₂′c₁⁴) ≤ 0.9556802` with `C̄₂′` as in Lemma 12.2 (the `10⁻⁶` added to `C̄₁`), at `C̄₁ = Σ cUp i (α_i² − α_{i−1}²)` and the upper values of the other constants | `jtProduct_at_certified` |
| proof of Theorem A | with `C̄₂′ = ½(C̄₁ − 2)R₀C₀ + ν(log 2)/2`, `ν ≤ 5/9 + 10⁻⁶` (no `10⁻⁶` added to `C̄₁`): the left-hand side of the criterion is monotone in every constant, `≤ 0.977589` for `C̄₁ ≤ 6.645022`, `< 1` for `C̄₁ ≤ 6.759321`, and the product of the upper values exceeds `1` at `6.759322` | `JTConstants.c2bar_le`, `JTConstants.bracket_le`, `JTConstants.jtLHS_le`, `jtProduct_at_bound`, `JTConstants.jtLHS_certified`, `jtProduct_at_threshold`, `JTConstants.jtLHS_lt_one`, `jtProduct_above_threshold` |
| Theorem A | Lemma 12.2 for the minor arcs from the Parseval decomposition, the shells and the major arcs; then the conclusion from Proposition 11.2 | `GoldbachLinnikK7.Cbar_le`, `GoldbachLinnikK7.minor_le`, `GoldbachLinnikK7.rep`, `GoldbachLinnikK7.lhs_le` |
| Sections 9.2, 16.1 | `x_i = min(1, 100i/1999)`; the weights `x_i² − x_{i−1}²` are nonnegative and sum to `1` | `xL_eq_min`, `wL_nonneg`, `sum_wL` |
| Section 16.1 | from `cUp`: `C̄₁^{(ϖ)} ≤ 6.644881340` (exactly `13276476239565011293/1998000500000000000`), and `β̄ = C̄₁^{(ϖ)}/2 + 0.0003 ∈ (3.322740, 3.322741]` | `cthUp_eq`, `cthUp_le`, `cthUp_le6`, `cthUp_gt6`, `betaBar_le`, `betaBar_gt`, `TwoPrimesSixLucas.betaBar_le_betaUp`, `TwoPrimesSixLucas.betaBar_le'` |
| proof of Theorem B | the bins combine to `E ≤ (β̄ − (1 − ω))A_LB + 0.61 d_B` | `TwoPrimesSixLucas.energy_le_betaBar`, `TwoPrimesSixLucas.energy_le_up` |
| proof of Theorem B, last paragraph of Section 16 | `m_e > 0.0034385` and `m_o > 0.0083849` at `A_LB ≤ 2.258826579`; `> 0.0065484`, `> 0.0114870` at `A_LB ≤ 2.255`; `> 0.0034383`, `> 0.0083847` with `β̄` rounded to `3.322741`; both negative at `β = 3.391` | `marginE_pos`, `marginO_pos`, `marginE_pos'`, `marginO_pos'`, `margins_pos_rounded`, `uniform_margins_neg` |
| Theorem B | the hypotheses give the conclusion | `TwoPrimesSixLucas.rep` |
| Theorem 9.5 | the shells combine to the per-class count `≤ (6.645022 + ε) T(c)` | `RomanovClassCap.cap` |
| Section 17 | `6.645022 < 6.7814 < 6.784973 < 8` | `cap_order` |
| Remark 14.2 | the polygon is symmetric under conjugation, its directions are within `10⁻¹⁵` of `kπ/36`, and every point of it has `|u| ≤ 0.790323` | `inD_conj`, `Pc_conj`, `Wsq_conj`, `Six_conj`, `thS_near`, `hhS_le`, `norm_le_of_inD`, `pos_on_D` |
| Remark 14.2 | the singular-series averages lie between their head and head plus tail; the prices and the major-arc part are at most their rational upper values | `K6Constants.R_le`, `K6Constants.R_ge`, `K6Constants.kp_le`, `K6Constants.cost_le`, `K6Constants.major_le`, `profile_le`, `c1dUp_ge_two`, `WeightedK6.sigma_le` |
| Remark 14.2 | `X(W)/W(1)² ≤ 0.883788` at `C₁ = 6.7814`, margin `≥ 0.116212343`; `≤ 0.884367` at `C₁ = 6.78498`; the criterion gives the conclusion | `XB_eq`, `S2_eq`, `S2_le`, `S2_margin`, `XB_lt`, `WeightedK6.rep`, `WeightedK6.rep_uniform`, `S2alt_le`, `cUp_one_le_B6alt`, `WeightedK6.rep_uniform_certified` |
| not in the paper | the same scheme with the twenty-point profile (`≤ 0.863214`) and a one-sided form for exactly six powers (`≤ 0.966441`) | `XA_eq`, `S1_eq`, `S1_le`, `XA_lt`, `WeightedK6.rep_profile`, `Q1_eq`, `Q1_le`, `OneSidedK6.rep` |
| Lemma 14.1, proof of Theorem D | `B₃ = A(3) + C̄₂″c₁⁴` is monotone in `C̄₁, c₁, A(3), R₀, C₀, p, log 2`; at `C̄₁ = 6.749476`, `c₁ = 0.743399`, `p = 4/9 − 2·10⁻⁹`, `A(3) = 0.013598`: `B₃² ≤ 0.999990694787` and `> 0.999990694786` | `JTConstants6.c2bar_le`, `JTConstants6.bracket3_le`, `b3E_sq_le`, `b3E_sq_gt`, `b3E_le`, `JTConstants6.bracket3_sq_le`, `JTConstants6.jtLHS6_le`, `JTConstants6.jtLHS6_lt_one` |
| paragraph after the proof of Theorem D | `B₃ < 1` still at `p = 4/9 − 4.3957579·10⁻⁵`; `B₃² ≤ 0.999990694793` with `log 2 ≤ 0.6931471806`, and `≤ 0.999990694363` at `p = 4/9`; `B₃ < 1` up to `C̄₁ = 6.749499` and `> 1` at `6.7495`; `> 1` at `c₁ = 0.7434` | `b3E_p_slack`, `b3E_sq_le_log2Up`, `b3E_sq_le_four_ninths`, `b3E_cbar_threshold`, `b3E_cbar_above`, `b3E_c1_above` |
| Theorem D | the two shells, the Parseval decomposition, the major arcs and Theorem 13.1 (a hypothesis) combine to the conclusion | `GoldbachLinnikK6.Cbar_le`, `GoldbachLinnikK6.minor_le`, `GoldbachLinnikK6.rep`, `GoldbachLinnikK6.lhs_le`, `GoldbachLinnikK6.bracket3_sq_le` |
| Lemma 15.10 | `p(1) = 1` and `c₂, c₃, c₄ < 0 < c₅` | `P1five_eq`, `c5K_signs` |
| Lemma 15.10 | **the certificate** `|p(u)| ≤ q|u|²` for every `u` in the polygon with `|u| ≤ 1`: rational brackets for `cos(π/32)`, `sin(π/32)` from nested square roots; the 64 directions within `k·10⁻²⁸` of powers of a rational point; a rational outer polygon; its frontier lies on its 64 edges; nonnegative Bernstein coefficients on every edge; the maximum modulus principle | `cos_sin_pi_div_32_bounds`, `om5_pow_sub`, `trig_checks`, `mem_Dout5`, `geom_checks`, `axis_checks`, `Dout5_bounded`, `frontier_Dout5`, `bern6_nonneg`, `edge_bound`, `edge_checks`, `k5_certificate` |
| proof of Theorem E | the upper values of `𝒢₁, …, 𝒢₄` are positive, and each `γ̂_K` is the square root of `𝒢_l𝒢_l′` rounded up at `10⁻¹²` | `GUp5_pos`, `gamUp5_sq`, `gamUp5_tight` |
| proof of Theorem E | `V̂ = 5859797061898558395923215226968982472760651/6184752906240000000000000000000000000000000 ≤ 0.947458557` at `C̄₁ = 6.749476` (the file writes `V` for `V̂`) | `V5_eq`, `V5_le`, `V5_margin`, `V5_lt_one_cert` |
| paragraph after the proof of Theorem E | `V̂` is affine and increasing in the mean constant, `< 1` at `7.070305`, `> 1` at `7.070306`, `≤ 0.930352389` at `6.645022`, `≤ 0.952686834` at `6.7814 + 10⁻⁶` | `V5_sub`, `V5_mono`, `V5_at_max`, `V5_above`, `V5_lt_one`, `V5_refined`, `V5_uniform` |
| proof of Theorem E | with real constants below their upper values and major-arc mean squares below `𝒢_l`, the Cauchy–Schwarz products are below `γ̂_K` and the criterion value is below `V̂` | `K5Constants.gram_le`, `K5Constants.c2bar_le`, `K5Constants.cs_le`, `K5Constants.value_le`, `K5Constants.value_lt_one`, `K5Constants.value_le_cert` |
| Theorem E | Proposition 15.1 with the certificate, Lemma 15.2, the shells and Theorem 15.9 (a hypothesis) combine to the conclusion | `GoldbachLinnikK5.minor_le`, `GoldbachLinnikK5.lower_ge`, `GoldbachLinnikK5.rep`, `GoldbachLinnikK5.value_le_cert` |
| Section 9.1 | `|2^μ − 2^ν| < 2^{max(μ,ν)}`, nonzero for `μ ≠ ν` | `abs_two_pow_sub_lt`, `abs_two_pow_sub_lt_of_le`, `two_pow_sub_ne_zero` |
| Sections 9.2, 16 | `L_n` is even exactly when `3 ∣ n`; `L_n` is increasing from `n = 1`; `|L_r − L_s| < L_{max(r,s)}`, nonzero for `r ≠ s`, and even when `3 ∤ r`, `3 ∤ s` | `lucas_mod_two`, `lucas_even_iff`, `lucas_lt`, `abs_lucas_sub_lt`, `lucas_sub_ne_zero`, `lucas_sub_even` |

Each hypothesis structure has a member (the `example`s at the end of the file), so no reduction holds
vacuously. For the two structures of Remark 14.2 the member is built from the cell-search claims
(`CellClaim`), which are numerical statements the file does not prove. The structure for Theorem E needs
no such claim: its certificate is the theorem `k5_certificate`.

## Hypotheses

Every analytic input is a field of a structure, not an axiom.

* `JTConstants` (Section 11): `0 ≤ c₁ ≤ 0.789439` (Lemma 11.3), `A(3) ≤ 0.013501`, `A(4) ≤ 0.003895`
  (Theorem 11.5), `1.936664 ≤ R₀ ≤ 1.937329`, `0 ≤ C₀ ≤ 0.6601618164` (Proposition 11.4), and
  `0 ≤ 1 − log P/log N ≤ 5/9 + 10⁻⁶`.
* `GoldbachLinnikK7`: the prime-pair bound on each stratum (Proposition 7.10); the enclosures; the
  Parseval decomposition, the diagonal bound (Lemma 12.1), the shell bound with the `2α` law (Lemma 9.1)
  and the major arcs, as in the proof of Lemma 12.2; the criterion (Proposition 11.2 at `(i, j) = (4, 3)`).
  The conclusion `Rep` is a `Prop` field.
* `TwoPrimesSixLucas`: the shift bound on each bin (Proposition 7.10); the enclosures; `0 ≤ ε ≤ 0.0003`;
  `0 ≤ A_LB ≤ 2.258826579`, `M_L(2,4) ≥ 1.993509772739`, `M_L(1,5) ≥ 1.993495331045` (the bounds of Section 16.2); the
  minor-arc energy bound with bin-wise shift constants (Lemma 16.3 with Corollary 9.3) and the assembly
  (Lemmas 16.2, 16.4, 16.5).
* `RomanovClassCap`: the per-class prime-pair bound on each stratum (Theorem 8.6); the enclosures; the
  per-group `2α` law for each shell (Lemma 9.4); the shell decomposition.
* `K6Constants`, `WeightedK6`, `OneSidedK6` (Remark 14.2): `0.66016 ≤ C₀ ≤ 0.6601618164`,
  `R₀ ≤ 1.937329`, `0 ≤ log P/log N ≤ 4/9` with `1 − log P/log N ≤ 5/9 + 10⁻⁶`; the computed heads
  within `10⁻⁸` (the head of `R₀` within `10⁻¹⁰`) and each singular-series average between its head and
  its head plus the tail; the shell-averaged sieve constants (the uniform constant `6.7814` is taken
  from the literature); Parseval, the major arcs and the diagonal; the cell-search claims; the
  minor-arc pricing of a certificate that dominates `|W|²` on the polygon; the criteria.
* `JTConstants6` (proof of Theorem D): `0 ≤ c₁ ≤ 0.743399`, `A(3) ≤ 0.013598`, `0 ≤ R₀ ≤ 1.937329`,
  `0 ≤ C₀ ≤ 0.6601618164`, `log P/log N ≥ 4/9 − 2·10⁻⁹`.
* `GoldbachLinnikK6`: the prime-pair bound on the two strata `|h| < N^{183/200}` and
  `N^{183/200} ≤ |h| < N` (Proposition 7.10 at `θ = 1/2`); the enclosures `cCl1` and `cUp` at `α = 1`;
  the Parseval decomposition and the shell bound; the major arcs at the selected `P` as one field;
  Theorem 13.1 (`∫_{𝓔 ∩ 𝔪} |S|² ≤ N^{0.98+o(1)}` for `𝓔 = {|G| ≥ c₁L}`) as one field; the mean-square
  lemma (Lemma 14.1); the criterion (Proposition 11.2 at `i = j = 3`).
* `K5Constants` (proof of Theorem E): `0 ≤ R₀ ≤ 1.937329`, `0 ≤ C₀ ≤ 0.6601618164`,
  `log P/log N ≥ 4/9 − 2·10⁻⁹`, and each singular-series sum at most its head plus the tail.
* `GoldbachLinnikK5`: the mean constant `C̄₁ ≤ 7.070305` in the `|u|²` price; the Parseval
  decomposition, the shells and the major arcs at the selected `P`; the major-arc mean squares
  `0 ≤ ms_l ≤ 𝒢_l` (Lemma 15.2); Cauchy–Schwarz on the major arcs for each split; the minor arcs
  (the certificate off `𝓔′ = {G/L ∉ 𝒟}`, the `|u|²` price, Theorem 15.9 on `𝓔′`) as fields; the
  criterion with its sign pattern (Proposition 15.1). The certificate itself is not a field.

## Not formalized

No main theorem of the paper and none of its analytic estimates: the level of distribution and its
uniformity in the residue (Sections 3–8), the sieve bound and the interval computation of `cUp`
(Sections 7, 10), the circle-method decomposition and its asymptotics, the `2α` law as a limit (Section 9),
the large-value and exceptional-set estimates (Lemma 11.3, Theorems 13.1 and 15.9), the transfer-operator
and window certificates behind the thresholds `c_k` (Lemmas 13.6, 15.7), the exact counts behind the
singular-series sums, the bound on `A_LB` and the local constants `M_L` (Section 16), and everything in
Section 17 after Theorem 9.5 (no density value is checked here). For Remark 14.2 also: the support
certificates of its polygon, the evaluation of its heads, and the positivity of its certificate
polynomials (an adaptive search over about `5·10⁵` polar cells). The computations that the paper cites
are checked by the programs in `../code/`.

The presence of this directory does not mean that any main theorem of the paper is machine-checked.

# Corrections and additions

## 2026-12-26, after release `P16-v1`

- **Section 1.3 (Related work): one paragraph and one reference added.** The released text cited W. Aquila,
  *Möbius and Liouville on prime complements in arithmetic progressions* (Hexagon 2612.00985v2, 19 December 2026),
  for its Theorem A only. Section 9.2 of that paper contains a statement of the form of Theorem 1.3 of this paper,
  and its page 31 reports a conditional lower bound for the Goldbach sum of the kind of Corollary 1.4. The related
  work should have said so, and the new paragraph, the second of Section 1.3, does. It states:
  - display (21) of that paper in the notation of this one: for a piecewise quadratic `C¹` function `f₀` with
    `f₀(t) = 1/2 − t` near `0` and `f₀(t) = 0` for `t ≥ 1/2 − h`, `h = 10⁻⁴`,
    `limsup_{N → ∞, N even} (𝔖(N) N)^{-1} |R(N) − 𝔖(N)(N − C(N)) + L Σ_{d ≤ N^{1/2−h}, (d, N) = 1} μ(d) f₀(log d / L) Δ(N; d)| ≤ c`
    with a constant `c` depending on `f₀`. It is derived there under a hypothesis (Hypothesis 1 of that paper),
    which includes the bound `c < 0.999414938` for some `f₀` and the estimate that the `n` with a prime factor at
    most `N^ρ` contribute `o(𝔖(N) N)` to `Σ_{n < N} Λ(N − n) |Λ_{N^z}(n)|` as `N → ∞` and then `ρ → 0`, uniformly
    for `z` in a compact set;
  - what page 31 of that paper reports: that the parts of the hypothesis have since been shown for the weights
    `Λ(N − n)`, the numerical bound by a formal proof and the others in communications to its author from
    C. Karalis and from L. Cervis (with `c < 0.9805` for another `f₀`); and that Karalis also showed, for a fixed
    `γ′ < 1/2` sufficiently close to `1/2`, that `C(N) = o(N)` and
    `Σ_{Q < k ≤ 2Q, (k, N) = 1} μ²(k) |Δ(N; k)| = o(𝔖(N) N / L²)`, uniformly in `Q ≤ N^{γ′}`, imply
    `liminf R(N)/(𝔖(N) N) > 0`, and the same with the Liouville function in place of `μ`. No proofs of the
    communicated statements are given there;
  - the comparison: Theorem 1.3 has the weight `log(K/k)`, no hypothesis, and the bound `C₁ η^{1/40}`, which tends
    to `0` with `η`, in place of `c`. With `|Z(N; K)| ≤ log K · E_K(N)` it gives the implication of Karalis for `μ`
    with `γ′ = 1/2 − η`, for every `η ≤ η₀` with `C₁ η^{1/40} < 1`, and Corollary 1.4 is the form in which the sum
    over all `k < K` is at most `δ 𝔖(N) N / L` and nothing is assumed on `C(N)`. In the other direction, his
    constant is numerical and his cutoff is lower than those of Theorem 1.3, where `η ≤ η₀ = 10⁻⁷` and `C₁` is not
    computed;
  - that an earlier note of the same author, *The least cap for removing primes below the square-root twisted
    level* (Hexagon 2611.01251v1, 28 November 2026; the new reference [4]), reports on its page 25, from notes in
    its supplement, a lower bound of this kind under a hypothesis at the level `N^{1/2−2^{-16}}`.
- **Nothing else changed.** No statement, proof or constant of the paper changed, and the statement and equation
  numbers are the same. The references [4]–[25] of the released PDF are now [5]–[26]. The PDF still has 22 pages.
- **`README.md`:** the paragraph on neighbouring announcements has four sentences on the same two texts, and the
  list of the directory's contents names this file. `history/` is unchanged.

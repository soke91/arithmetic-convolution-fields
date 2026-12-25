# P16-mobius-window-shifted-primes reproduction packet

Purpose: canonical working and public packet for `P16-mobius-window-shifted-primes.tex`.

Not in this file: ownership judgement or hashes; `PACKET.json` is authoritative for both.

This directory is self-contained for paper reading. It contains the LaTeX source, the PDF compiled from it, and
under `history/` the source of an earlier draft.

## Reproduce

**The paper.** `P16-mobius-window-shifted-primes.tex`, *The negative part of a truncated Möbius window along
shifted primes* (22 pp.). **It has not been refereed.** What it states (statement numbers as in the PDF):

Throughout, `N` is even, `L = log N`, `0 < η ≤ 1/20`, `K₋ = N^{1/2−η}`, `K₊ = N^{1/2+η}`,
`F_K(m) = Σ_{d | m} μ(d) (log(m/(Kd)))₊`, `D_η(m; N) = F_{K₋}(m) − F_{K₊}(m)`, `𝔖(N)` is the singular series of
the binary Goldbach problem, and

    Y_η(N) = (𝔖(N) N)^{-1} Σ_{m < N, m squarefree and composite} Λ(N − m) |D_η(m; N)| ,
    X_η(N) = (𝔖(N) N)^{-1} Σ_{m < N, m squarefree} Λ(N − m) (D_η(m; N))₋ ,

where `x₊ = max(x, 0)` and `x₋ = max(−x, 0)`. For squarefree `m > 1`,
`D_η(m; N) = −μ(m) (Λ_{K₊}(m) − Λ_{K₋}(m))` with the truncated von Mangoldt function
`Λ_K(m) = Σ_{d | m, d ≤ K} μ(d) log(K/d)` (Lemma 2.1).

* **Theorem 1.1.** There are absolute constants `C₀` and `η₀ ∈ (0, 1/20]` such that for every `η ∈ (0, η₀]`
  there is `N₀(η)` with `Y_η(N) ≤ C₀ η^{1/40}` for every even `N ≥ N₀(η)`. The proof takes `η₀ = 10⁻⁷` and gives
  the exponent `3/100`. It uses an upper bound sieve and the prime number theorem, no result on primes in
  arithmetic progressions and no ineffective estimate; `C₀` and `N₀(η)` are not computed. No bound is stated for
  `η > η₀` or for `η` depending on `N`, and no lower bound is proved.
* **Corollary 1.2.** `X_η(N) ≤ Y_η(N)` for every even `N` and every `η ∈ (0, 1/20]`; consequently
  `limsup_{η ↓ 0} limsup_{N → ∞, N even} X_η(N) = 0`.
* **Theorem 1.3.** Let `R(N) = Σ_{n < N} Λ(n) Λ(N − n)`, `C(N) = Σ_{n < N} Λ(n) μ(N − n)`,
  `Δ(N; k) = Σ_{n < N, n ≡ N (mod k)} Λ(n) μ(N − n) − C(N)/φ(k)` for `(k, N) = 1`, and
  `Z(N; K) = Σ_{k < K, (k, N) = 1} μ(k) log(K/k) Δ(N; k)`. There is an absolute constant `C₁` such that for every
  `η ∈ (0, η₀]` there is `N₁(η)` with
  `|R(N) − 𝔖(N)(N − C(N)) + Z(N; N^{1/2−η})| ≤ C₁ η^{1/40} 𝔖(N) N` for every even `N ≥ N₁(η)`. The thresholds
  `N₁(η)` are not effective: this proof uses the Bombieri–Vinogradov theorem.
* **Corollary 1.4, under Hypothesis (FE).** Let `E_K(N) = Σ_{k < K, (k, N) = 1} μ²(k) |Δ(N; k)|` and
  `𝒜(N) = ∏_{ϱ > 2, ϱ ∤ N} (1 − 1/(ϱ(ϱ − 1)))`. If `η ∈ (0, η₀]`, `N ≥ N₁(η)` is even, `K = N^{1/2−η}`, `δ > 0`
  and `E_K(N) ≤ δ 𝔖(N) N / L`, then `R(N) ≥ (1 − 𝒜(N) − 2C₁ η^{1/40} − δ/2) 𝔖(N) N`. Hypothesis (FE) is that
  inequality for every sufficiently large even `N`, for a given `η` and `δ`. It is not proved, and the paper makes
  no unconditional statement on Goldbach's problem. The lower bound is positive only for the even `N` with
  `1 − 𝒜(N) > 2C₁ η^{1/40} + δ/2`, so the corollary does not apply to all even `N` with one choice of `η`.
  Public sources of the hypothesis, as the paper cites them: the hypothesis `EH_μ` of J.-J. Huang and H. Li
  (arXiv:2005.03811v2, p. 4) with their remark, after Murty and Vatwani, that the single class `n ≡ N` suffices
  (p. 5), which at level `N^{1/2−η}` implies (FE); hypothesis (5) of Theorem A of M. Aoki (preprint, revision R11
  of 5 November 2026, doi:10.5281/zenodo.24094000), stated at the cutoff `√N (log N)^{12}` with the saving
  `(log N)^{-3}`, which implies (FE) for every `η` and `δ`; and an absolute-value condition of the same kind at a
  cutoff above `√N` in the paper of `P1-mobius-fixed-class/` in this repository.

**Neighbouring announcements.** Statements on Möbius divisor sums along shifted primes were announced by other
authors before this directory was published; all are preprints. W. Aquila (Hexagon 2611.01098, 26 November 2026)
bounds the moments `Σ_{p < N} |M_R(N − p)|^s`, `0 < s ≤ 2`, of the sharp divisor sum
`M_R(n) = Σ_{d | n, d ≤ R} μ(d)`. Y. Shmalo (doi:10.5281/zenodo.25154155, 13 December 2026, current version of
15 December) states, for `m ∈ (X, 2X]` with `m − 2` prime, the bound `O(ε^{3/50})` for the normalised mean of
`|Λ(m) − (1 − μ(m)) A_ε(m)|`, where `A_ε` is a divisor sum of length `X^{1/2−ε}`; this is the statement for twin
primes that corresponds to Theorem 1.1, with a larger exponent. His second note (doi:10.5281/zenodo.25156426,
same dates) treats `m − h` prime. M. Wakid (Hexagon 2612.04274, 19 December 2026, version 2 of 24 December;
doi:10.5281/zenodo.25432384) treats `N − p` with `p` weighted by a smooth function of `p/N` supported in
`(1/3, 1/2)`: bounds for the mean absolute value of central divisor sums, the signed sum of the truncated von
Mangoldt function at levels `√N e^h`, and a formula for the weighted Goldbach count whose error term is smaller
than that of Theorem 1.3 and whose range of `K` reaches `√N`. His second note (Hexagon 2612.07344, 24 December
2026; doi:10.5281/zenodo.25613509) bounds absolute moments of the value at the level `√j` and of second
differences in the level. The paper uses none of these results; its Section 1.3 describes each of them and states
the comparison.

**History.** `history/2026-12-07/clipped_certificate_property_b.tex` is the LaTeX source of an earlier,
incomplete draft of this paper as it stood on 7 December 2026, unchanged and under the file name it had then; its
SHA-256 is in `PACKET.json` and in `NOTICE-2026-12-25.md` at the root of the repository. That draft states the
result for the negative part only, without a rate and with thresholds that are not effective, and it marks the
proofs of three of its propositions as not written out. The released text does not follow that draft's plan: it
bounds the absolute value by a different argument, which is written out in full. The proof notes of 12 November
2026 whose hash is also in the notice are working notes; they are not part of this directory.

**Code.** No ancillary code exists: there are no `code/`, `results/` or `lean/` directories.

## Provenance

Source paths and SHA-256 digests are in `PACKET.json`.

## Formalization

Status: `none`. No formalization accompanies this paper.

# P17-mobius-window-short-intervals reproduction packet

Purpose: canonical working and public packet for `P17-mobius-window-short-intervals.tex`.

Not in this file: ownership judgement or hashes; `PACKET.json` is authoritative for both.

This directory is self-contained for paper reading. It contains the LaTeX source, the PDF compiled from it, and
under `history/` the source and the PDF of the first version of the manuscript.

## Reproduce

**The paper.** `P17-mobius-window-short-intervals.tex`, *The negative part of a truncated Möbius window along
shifted primes on short intervals* (19 pp.). **It has not been refereed.**

Notation: `N` is an even integer, `L = log N`, `K₋ = N^{1/2−η}`, `K₊ = N^{1/2+η}`,
`F_K(m) = Σ_{d | m} μ(d) (log(m/(Kd)))₊`, `D_η(m; N) = F_{K₋}(m) − F_{K₊}(m)`, `x₊ = max(x, 0)`, `x₋ = max(−x, 0)`,
`P⁻(m)` is the least prime factor of `m`, and `𝔖(N)` is the singular series of the binary Goldbach problem. For
fixed `0 < ξ ≤ 1/100` put `Y = N^{21/40+ξ}` and

    Ξ_η(N) = (𝔖(N) Y)^{-1} Σ_{Y < m ≤ 2Y, m squarefree} Λ(N − m) (D_η(m; N))₋ .

`E = 1 − (1 + log log 2)/log 2 = 0.08607…` is the exponent in Ford's theorem on integers with a divisor in a dyadic
interval. What the paper states (statement numbers as in the PDF):

* **Theorem 1.1.** There is an absolute constant `C_*` such that for every `η ∈ (0, 1/2000]` there is `N₀(η, ξ)`
  with `Ξ_η(N) ≤ C_* η^{E/2}` for every even `N ≥ N₀(η, ξ)`; here `E/2 = 0.0430…`. Consequently
  `limsup_{η↓0} limsup_{N→∞, N even} Ξ_η(N) = 0`. The parameter `η` is fixed before `N → ∞`. The theorem is an upper
  bound; no lower bound for `Ξ_η(N)` is proved.
* **Theorem 1.2.** The squarefree `m ∈ (Y, 2Y]` are sorted by their least prime factor `p`. Put `t_p = log p / L`,
  `ℓ_p = min(log p, 2ηL)` and `b_p = ℓ_p / log p`; `S_{p,Y}` and `W_{p,Y}` are the support mass and the quadratic
  moment of the class of `p`, defined in display (2.5) of the paper. For `0 < η ≤ 10⁻³` and every even
  `N ≥ N₂(η)`, with an absolute constant `C`:
  (i) `(D_η(m; N))₋ = 0` for every integer `m ∈ (Y, 2Y]` with `P⁻(m) > 2Y/K₋ = 2N^{1/40+ξ+η}`;
  (ii) `W_{p,Y} ≤ C b_p 𝔖(N) Y/p` for every prime `p ≤ 2Y/K₋` with `p ∤ N`;
  (iii) `S_{p,Y} ≤ C t_p^E 𝔖(N) Y ℓ_p/(p log p)` for every prime `p ≤ N^{1/1000}` with `p ∤ N`;
  (iv) `Σ_{Y < m ≤ 2Y, m squarefree, P⁻(m) > N^θ} Λ(N − m) (D_η(m; N))₋ ≤ C (η/θ) 𝔖(N) Y` for every real `θ ≥ 2η`.
* **Remark 9.2.** The same proof bounds the absolute value: for `η` and `N` as in Theorem 1.1,
  `Σ_{Y < m ≤ 2Y, m squarefree} Λ(N − m) |D_η(m; N)| ≤ C η^{E/2} 𝔖(N) Y`.

The proofs use Selberg's sieve for integers in arithmetic progressions, the estimates of Mertens and Chebyshev, a
bound for `Σ_{d ≤ t} μ(d)/d`, and two bounds of Ford for integers without small or without large prime factors.
They use nothing about primes in short intervals or in arithmetic progressions. The paper contains no statement
about Goldbach numbers in short intervals.

**Constants.** The constants `C_*` and `C` are absolute. As the proof is written they are very large. The paper
computes no constant and no threshold, and no effectivity is claimed.

**Neighbouring announcements.** Bounds for related Möbius divisor sums over long ranges have been announced by
W. Aquila (Hexagon 2611.01098v1, 26 November 2026), by Y. Shmalo (two preprints, Zenodo
doi:10.5281/zenodo.25222068 and doi:10.5281/zenodo.25221928, the versions of 15 December 2026 of the records
doi:10.5281/zenodo.25154155 and doi:10.5281/zenodo.25156426) and by M. Wakid (Hexagon 2612.04274v2, 24 December
2026; first version 19 December 2026). In each of them the integers `N − p`, or `m`, range over an interval whose
length is of the order of its endpoint, and none of them bounds a sum over a window `(Y, 2Y]` as above. The
introduction of the paper says what each of them bounds. The paper uses none of them.

**The companion paper.** The same sum over all squarefree `m < N`, normalised by `𝔖(N) N`, is the subject of the
paper in `P16-mobius-window-shifted-primes/`. The present paper cites it for comparison; no proof here uses it.

**History.** `history/2026-12-25/` holds the first version of this manuscript, LaTeX source and PDF (17 pp.),
unchanged; their SHA-256 values are in `PACKET.json` and in `NOTICE-2026-12-25.md` at the root of the repository
(Section 3 of the notice is this paper). That version states the main claim under two hypotheses, (DS) and (RW),
which are upper bounds for the number of integers with a divisor in a given interval along `N − Dn`; its rate
under them is `η^{E/4}`. The present version has no hypothesis, and it neither states nor uses (DS) or (RW): the
bound for the support that they supplied is now Proposition 7.1, which rests on Proposition 6.4, proved in the
text. The source in `history/` names the companion's directory `P16-clipped-certificate`; the directory is
`P16-mobius-window-shifted-primes/`.

**Not in this directory.** The notice also gives the SHA-256 of proof notes of 14 November 2026 and says that the
proofs of the two auxiliary estimates are in them. They are working notes and are not part of this directory; the
proofs of Propositions 6.3, 6.4 and 7.1 in the paper follow a different argument from that of the notes. No
ancillary code exists: the paper is a proof and quotes no computed evidence, so there is no `code/`, `results/` or
`lean/` directory and nothing to run.

## Provenance

Source paths and SHA-256 digests are in `PACKET.json`.

## Formalization

Status: `none`. No formalization accompanies this paper.

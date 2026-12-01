# Lean 4 companion: elementary core of `P15-small-primes-goldbach.tex`

A standalone Lean 4 / mathlib project (toolchain `leanprover/lean4:v4.33.1`, mathlib `v4.33.1`). From this
directory:

```text
lake exe cache get
lake build
lake env lean Axioms.lean
```

The first command fetches mathlib's prebuilt library, the second elaborates `GoldbachSmall/Basic.lean`, and the
third prints the `#print axioms` block that `axioms.txt` stores. No `sorry`; only the standard axioms `propext`,
`Classical.choice`, `Quot.sound` occur (`mod3_pointwise` does not use `Classical.choice`).
Statement numbers below are those of the paper.

No analytic statement is an axiom. Where a theorem needs an analytic or computational input, the input
is an explicit hypothesis of that theorem.

| Lean name | paper | status |
|---|---|---|
| `local_factor_coprime`, `local_factor_dvd` | (8.1), the two cases `p ∤ N`, `p ∣ N` | full |
| `binary_local_factor` | Lemma 9.3 (the product `∏(1 - 1/(p-1)) = 𝔖(M) e^{-γ}/log D'`) | full (the identity; Mertens not formalized) |
| `chen_local_factor` | Lemma 9.4, last step | full (the identity) |
| `twin_local_factor` | Lemma 2.1(i), Euler factor at `p ∣ h` | full (the identity) |
| `ternary_converse` | Proposition 1.9 | full |
| `barrier_pointwise`, `barrier`, `evenAfter_range` | Proposition 1.4(b) | full (counting form over finite sets) |
| `mod3_pointwise` | Proposition 1.4(c), pointwise step | full (the six-to-one count is not formalized) |
| `union_bound` | Proposition 1.4(a), union bound | full (the prime number theorem step is not formalized) |
| `richert_positivity` | Theorem 1.8(a), "positivity forces few prime factors" | full |
| `richert_min_value` | Theorem 1.8(a), value of the bracket at `u = 4/(4-c)` | full (the minimality in `u` is not formalized) |
| `sifted_Omega_le` | Remark 9.1 (`λ = 0`) | full |
| `chen_weight` | Lemma 9.2 | full, with the sets `𝓜₃^β ∪ 𝓜₄^β`, `𝓜₃^0` encoded by (number of small factors, number of factors) |
| `explicit_corollary` | Corollary 1.7 | hypotheses: binary Goldbach to `4·10^18`, Theorem 1.6 |

Not formalized: no main theorem of the paper, none of its analytic estimates (explicit formula, zero sums,
mean squares, circle method, linear sieve, Mertens), and not the computer-assisted Proposition 7.6, which is
checked by the programs in `../code/`.

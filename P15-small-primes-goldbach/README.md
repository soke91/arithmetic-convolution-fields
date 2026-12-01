# P15-small-primes-goldbach reproduction packet

Purpose: canonical working and public packet for `P15-small-primes-goldbach.tex`.

Not in this file: ownership judgement or hashes; `PACKET.json` is authoritative for both.

This directory is self-contained for paper reading and evidence reproduction. It
contains 4 Python files and 12 committed result files. Files
under `code/` and `results/` are generated from the exact sources and hashes in
`PACKET.json`; do not edit those copies.

## Reproduce

**What the code verifies.**

| script | paper | what it checks |
|---|---|---|
| `code/goldbach_fpos_interval.py` | Proposition 7.6, Appendix A (first program) | `F(L) > 0` for every `L = log N >= 41.614`, in interval arithmetic (mpmath at 40 digits, real roots isolated with sympy): 6303 + 58 cells on `[41.614, 1000]` and one tail box for `L >= 1000`; also the constants of the Appendix A table |
| `code/goldbach_fpos_arb.py` | Proposition 7.6, Appendix A (second program) | the same statement, written independently, in ball arithmetic (Arb through python-flint, 128 bits): 9193 cells and tail boxes from `L* = 1000` and `L* = 42.83`; term-by-term comparison with the first program at five points |
| `code/goldbach_fpos_float.py` | Appendix A, the floating-point evaluation at 406 points | a consistency check, not a proof: `F` in natural units at 400 points of `[41.614, 1000]` and at `L = 10^4, 10^6, 10^10, 10^20, 10^50, 10^100`, with term agreement against the first program |
| `code/goldbach_threshold_certificate.py` | Theorem 1.8(b), (c), Section 9 | certified enclosures (Arb, 128 bits) of `Phi_B` at the two parameter points of the proofs: `Phi_B(theta, zeta, beta; 4) = 6.1193e-5` (k >= 3.7285) and `Phi_B(theta, zeta, beta; 3.9171) = 9.9039e-5` (k >= 3.7032), with the side conditions checked exactly |

The other numbers of Section 9 that the paper labels floating point and not certified (the thresholds of
Remark 9.1, and `k* = 3.728456`, `3.789286`, `3.703133`, `3.7011`) are not computed here.

**Running it.** From this directory (each script locates `results/` relative to itself):

```text
python -m pip install mpmath sympy numpy python-flint
python -X utf8 code/goldbach_fpos_interval.py
python -X utf8 code/goldbach_fpos_arb.py
python -X utf8 code/goldbach_fpos_float.py
python -X utf8 code/goldbach_threshold_certificate.py results/goldbach_threshold_certificate
```

Tested with CPython 3.12.10 on Windows 10 (x86-64), mpmath 1.3.0, sympy 1.14.0, numpy 2.5.3, python-flint 0.9.0.
Every script is single-threaded, needs less than 1 GB of memory, and needs no network access.

Order matters for two of them: `goldbach_fpos_arb.py` reads `results/goldbach_fpos_interval.json` (only for its
reported point comparison), and `goldbach_fpos_float.py` imports `code/goldbach_fpos_interval.py` and reads
`results/goldbach_fpos_interval_constants.json`. Each run **overwrites** its own files in `results/`; the shipped
files are the authors' runs, and a rerun reproduces them except for the timing fields.

| script | runtime (measured) | writes | verdict lines |
|---|---|---|---|
| `goldbach_fpos_interval.py` | about 2 minutes | `results/goldbach_fpos_interval.{txt,json}`, `goldbach_fpos_interval_constants.json`, `goldbach_fpos_interval_cells_compact.csv`, `goldbach_fpos_interval_cells_secondary.csv` | last line: `PASS primary (L >= 42.83): True; PASS secondary (L >= 41.614): True` |
| `goldbach_fpos_arb.py` | about 10 seconds | `results/goldbach_fpos_arb.{txt,json}`, `goldbach_fpos_arb_cells.csv` | last line: `PASS: True` |
| `goldbach_fpos_float.py` | about 3 minutes | `results/goldbach_fpos_float.{txt,json}` | `V1 constants pass=True`, `V5 c monotone pass=True`, `V2 pass=True  V4 pass=False`, and the `V3` line with `'points': 406, 'bad': []` and `'pass': True` |
| `goldbach_threshold_certificate.py` | about 5 seconds | `results/goldbach_threshold_certificate.{txt,json}` | `P1 PASS`, `P2 PASS`, `P3_b PASS`, `P3_c PASS` |

**Where the paper's numbers are in the output.**

* First program (`results/goldbach_fpos_interval.txt`): the `compact` line has `"min_rel": 0.0501...` on
  `[42.83, 42.851415]` (the paper's 5.01 %), the `secondary` line `"min_rel": 0.005457...` on
  `[41.614, 41.634807]` (0.546 %), and the line `tail [1000, inf): F >= 0.0157826` (F >= 0.01578 for L >= 1000);
  `"bisections": 0` and `"fails": []` on both ranges.
* Second program (`results/goldbach_fpos_arb.txt`): the `cells:` line has 9193 cells, 0 bisections, 0 fails and
  `min F_lo/main_hi 0.5280 %` on `[20807/500, 5202/125]` = `[41.614, 41.616]`; the next line `4.9978 %` on
  `[4283/100, 5354/125]` = `[42.83, 42.832]`; the tail lines give `F >= 1.543749e-02` (L >= 1000) and
  `F >= 1.181208e-03` (L >= 42.83).
* At the five comparison points every error term and `F` of the second program lie inside the first program's
  enclosures (`inside=True`). The main term does not (`inside=False`), because the second program uses its own
  Euler products over `p <= 2*10^6`; recomputed with the Euler-product values printed in Appendix A it agrees
  with the first program to relative `2.5e-13` or better (`main with Appendix A Euler values`).
* Floating-point evaluation (`results/goldbach_fpos_float.txt`): `'points': 406, 'bad': []`, minimum
  `F/main = 0.5465 %` at `L = 41.614`.
* Threshold certificate (`results/goldbach_threshold_certificate.txt`): `PhiB certified in
  [61193585239680e-18, 61193585239681e-18]` at point (b) and `[99039416994859e-18, 99039416994860e-18]` at
  point (c).

**The one refuted check.** `goldbach_fpos_float.py` reports `V4 pass=False`. V4 predicted that two alternative
forms of error terms (`1/N^2` for `1/N` in the bound for `P/N`, and `(0.6N)^{1/3} log_2(0.6N)` for
`N^{1/3} L/log 2` in `E_pp,n`) change `F` by less than `1e-15`; the change is up to `7.8e-10` (at `L = 41.614`,
where `F = 2.5e-4`). It does not affect Proposition 7.6: in both places `F` uses the form with the larger error
term, as Lemma 7.1 and Appendix A state, and every other check passes.

**Parameter choice.** The Parseval cutoff `T_P` of the first program is 10. It was set after a preliminary run with
`T_P = 3`, made before the recorded run; Lemma E1 holds for every `T > 0`, so the choice affects only how tight the
enclosures are, not their validity.

The computation takes as given the inputs the paper names: the zero-counting bound of Bennett, Martin, O'Bryant
and Rechnitzer, the bounds of Rosser and Schoenfeld and of Schoenfeld, and the verification of the binary
Goldbach conjecture up to `4*10^18`. GRH enters the derivation of `F`, not the computation.

**Lean.** `lean/` is a Lean 4 development of the paper's elementary steps. From that directory, with the toolchain
`lean/lean-toolchain` names:

```text
lake exe cache get
lake build
lake env lean Axioms.lean
```

The first command fetches mathlib's prebuilt library; the second elaborates the library; the third prints the
`#print axioms` block that `lean/axioms.txt` stores. A clean run reports no errors, and every theorem's axiom set
is contained in mathlib's standard `[propext, Classical.choice, Quot.sound]`; a `sorryAx` on any line would mean
that statement is not proved. `lean/README.md` lists exactly which of the paper's statements are formalized.

## Provenance

Artifact-level source paths and SHA-256 digests are in `PACKET.json`.

## Formalization

Status: `library-in-packet`. A standalone Lean 4 / mathlib v4.33.1 project (lean/) formalizing the elementary steps of the paper: the local factors of the singular series ((8.1), Lemmas 2.1, 9.3, 9.4), Proposition 1.9, Propositions 1.4(a)-(c) in counting form, the positivity and bracket-value steps of Theorem 1.8(a) and Remark 9.1, the weight of Lemma 9.2, and the assembly of Corollary 1.7 from binary Goldbach up to 4*10^18 and Theorem 1.6 as explicit hypotheses. No sorry; axioms in lean/axioms.txt (propext, Classical.choice, Quot.sound only). No main theorem, no analytic estimate and not the computer-assisted Proposition 7.6 is formalized, and lean/README.md states the boundary statement by statement.

The presence of a Lean directory does not mean the paper's main theorem is
machine-checked; consult the manuscript appendix and the files themselves for
the formalization boundary.

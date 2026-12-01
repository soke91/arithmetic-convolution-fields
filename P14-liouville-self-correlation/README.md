# P14-liouville-self-correlation reproduction packet

Purpose: canonical working and public packet for `P14-liouville-self-correlation.tex`,
*A constant saving in the binary additive problem for the Liouville function*.

Not in this file: ownership judgement or hashes; `PACKET.json` is authoritative for both.

This directory is self-contained for paper reading and evidence reproduction. It
contains 0 Python files and 0 committed result files.

## Reproduce

This paper is a proof and carries no computation: it quotes no measured number, so there is
nothing to run apart from the Lean development.

What can be re-checked mechanically is the Lean 4 development in `lean/`, which formalizes the
paper's elementary steps. From that directory, with the toolchain `lean/lean-toolchain` names:

```text
lake exe cache get
lake build
lake env lean Axioms.lean
```

The first command fetches mathlib's prebuilt library; the second elaborates the library; the third
prints the `#print axioms` block that `lean/axioms.txt` stores. A clean run reports no errors, and
every theorem's axiom set is mathlib's standard `[propext, Classical.choice, Quot.sound]`; a
`sorryAx` on any line would mean that statement is not proved.

`lean/README.md` lists exactly which of the paper's statements are formalized. The analytic
inputs -- the variance bounds of Klurman, Mangerel and Teräväinen, Halász's theorem, the zero-free
regions and large-sieve estimates, the GRH estimates, and the analytic parts of Sections 4--11 --
are not formalized, and neither is any main theorem. Where a formal statement needs an analytic
input, that input is an explicit hypothesis of the Lean theorem.

## Provenance

Artifact-level source paths and SHA-256 digests are in `PACKET.json`.

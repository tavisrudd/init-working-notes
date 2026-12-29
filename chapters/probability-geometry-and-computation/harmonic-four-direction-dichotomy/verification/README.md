# Verification for Harmonic Four-Direction Support Spectrum Dichotomy and Permutation X-Rays

All theorems, propositions, and lemmas in this chapter are proved analytically in the text without external solvers. The script `verify_harmonic_45.py` provides independent exact-arithmetic verification (Python 3 standard library only; exact integers and `fractions.Fraction`) for the finite combinatorial and witness checks marked `\evidence{harmonic-45-verify}` and for the five-direction boundary example in Section `sec:limits`.

## Replay command

Run from this `verification/` directory:

```sh
python3 verify_harmonic_45.py --check
```

Expected output (matching `harmonic-45-verify.txt` byte for byte, completing in under 0.1 s):

```text
[PASS] 8-orbit linear identities verified (24 Type-B + 36 Type-A = 60 pairs exhausted).
[PASS] Non-harmonic 5+5, 6+6, 7+7 families verified for 6 cross-ratios.
[PASS] U_4 permutation witnesses verified for d_H = 4, 6, 7, 9 (generates Z_{>=4} \ {5}).
[PASS] Positive-characteristic 5+5 U_4-ghosts verified in F_5^2 (char 5) and F_9^2 (char 3).
[PASS] Alpers--Larman U_5 n=7 binary ghost on 8x8 verified (refutes U_5 n=7 gap).
ALL CHECKS PASSED.
```

## What is checked

1. **Lemma `lem:five-line-identities`:** Exhaustive enumeration of all 12 Type-B and 13 Type-A valid matching permutations and all 60 disjoint pairs (24 Type-B, 36 Type-A), symmetry reduction to the 8 orbits **B1**--**B2** and **A1**--**A6**, and exact integer coefficient verification of all 8 linear identities.
2. **Proposition `prop:nonharmonic-witnesses`:** Exact rational verification of the $5+5$, $6+6$, and $7+7$ binary $U_\mu$-ghost families at six cross-ratios $\mu \in \{-2, 3, -3, 1/3, 2/3, 5/2\}$.
3. **Theorem `thm:permutation-spectrum`:** Exact verification that the four explicit permutation pairs at $d_H \in \{4, 6, 7, 9\}$ are valid permutations sharing both diagonal and anti-diagonal X-rays.
4. **Proposition `prop:char-3-5-exceptions`:** Exact verification of the $5+5$ binary $U_4$-ghosts in $\mathbb{F}_5^2$ (characteristic 5) and $\mathbb{F}_9^2$ (characteristic 3).
5. **Section `sec:limits` boundary example:** Exact verification of the $7+7$ binary ghost on $\{0, \dots, 7\}^2$ for the five-direction lattice frame $U_5 = \{(1,0), (0,1), (1,1), (1,-1), (-2,1)\}$.

## SHA-256 digests

- `verify_harmonic_45.py`: `d6bb0e4f97223fb7aa0608bf180470aeed281c511d08fb2e01abfb92afd7e8f5`
- `harmonic-45-verify.txt`: `f09ea544c9e8a0a15d4e2bb47521b6be174b4e17755d7c4bab87f7a0b9575df0`
- `harmonic-45-verify.txt`: `0d8a29a91bddcbf3988d9c62d5eb1a4c11488adadcd34d309d96b1fe28c93043`

# Verification for `vertex-supported-switching-polynomials`

Every theorem, proposition, lemma, and corollary in this chapter is proved analytically in the text and does not depend on computation. This directory holds independent exact integer and rational checks corroborating `thm:partition-simplex`, `thm:graphic-class`, and the boundary counterexamples discussed in `sec:limits`.

## Script and replay

- Script: `verify_vertex_supported.py` (Python 3 standard library only, exact integer and `fractions.Fraction` arithmetic, deterministic).
- Expected output: `verify_vertex_supported.txt`.
- Replay command (from this directory):
  ```sh
  python3 verify_vertex_supported.py
  ```
- Expected runtime: under 1 second.
- Expected final line: `ALL CHECKS PASSED.` The full stdout must match `verify_vertex_supported.txt` byte for byte.

## SHA-256

- `verify_vertex_supported.py`: `9ce6614e61a9f3558e8c99b2c9f6835d046e6df3be9992ea1842516b1de7f582`
- `verify_vertex_supported.txt`: `66d0f5898cd7c0b54fa164b5f7892872a46396af89d6f97ae72ace0ca520a016`

## Scope of checks

1. **Rank-3 root systems and non-Weyl crystallographic arrangements**: exact sparse expansion of `F_S` and exact deletion-contraction vertex count `|Vert(Z(S))| = T_{M(S)}(2, 0)` for `A_3`, `B_3`, `C_3` (primitive in its root lattice `Z^3`), and `G_2 x A_1` (all vertex-supported), and for the non-Weyl crystallographic arrangements `A(7,1)` (`|supp| = 40 > 32`), `C_3` minus its highest root (`48 > 40`), `B_3` minus its highest root (`52 > 40`), and `B_3` plus four diagonals (`192 > 96`).
2. **Exhaustive single-vector extensions in `R^3`**: exact search over all candidate vectors `w in R^3` (necessarily differences of same-sign vertices of `Z(S_0)`) for `A_2 x A_1` (3 hits, all `B_2 x A_1`), `B_2 x A_1`, `G_2 x A_1`, `A_3`, `B_3`, and `C_3` (0 hits).
3. **Partition-Simplex family `S(P)`**: exact verification of `|supp(F_{S(P)})| = |Vert(Z(S(P)))| = prod(p_t + 1)! - 2 prod(p_t)!` and `max |c| = 1` for all 3 partitions of 3 (`d = 2`), all 7 partitions of 5 (`d = 4`), and 6 partitions of 7 (`d = 6`).
4. **2-connected canonical graphic realizations (`n = 4, 5, 6`)**: exhaustive check of all 2-connected graphs on `n = 4` (10 graphs) and `n = 5` (238 graphs), and all 2-connected `(C_4, K_4 - e)`-free graphs on `n = 6` (421 graphs), recovering precisely `K_4`, `C_5`, `K_5`, and `K_6`.

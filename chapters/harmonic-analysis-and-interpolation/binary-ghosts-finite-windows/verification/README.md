# Verification for `binary-ghosts-finite-windows`

All theorems in this chapter are proved conceptually in the text and do not depend on computation. This directory holds independent exact small-case checks supporting Lemma `lem:crt-qn`, Theorem `thm:qn-optimal`, Theorem `thm:simultaneous-binary-ghost`, Theorem `thm:rank1-unconditional`, and Proposition `prop:finite-support-ghost`.

## Script and replay

- Script: `verify_binary_ghosts.py` (Python 3 standard library only, deterministic, no external packages).
- Recorded output: `verify_binary_ghosts.txt` (manifest and SHA-256 hashes in `verify_binary_ghosts.txt`).
- Replay command (from this directory):
  ```sh
  python3 verify_binary_ghosts.py
  ```
- Expected runtime: ~2 seconds.
- Expected final line: `ALL CHECKS PASSED.`

## Scope of checks

1. **CRT Lemma (`lem:crt-qn`) for all 2 <= n <= 60** (including all 23 non-squarefree moduli): exact coefficients in `{-1, 0, 1}`, exact counts `2^(omega(n)-1)` of each sign, exact polynomial annihilation `Phi_n(X) * Q_n(X) = 0 mod (X^n - 1)` in `Z[X]`, and exact DFT support `{k in Z/nZ : gcd(k, n) = 1}`.
2. **Sharp minimum-support optimality (`thm:qn-optimal`)**: exhaustive enumeration over `{-1, 0, 1}^n` for `n in {4, 6, 8, 9, 10, 12}` and over `{-2, -1, 0, 1, 2}^n` for `n in {4, 6, 8, 9}`, confirming `min |supp(a)| = 2^omega(n)` and exact coincidence of minimizers with shifted dilated scalar multiples of `Q_n`.
3. **Multi-dimensional, multi-window, finite-group, and finite-support ghosts (`thm:simultaneous-binary-ghost`, `thm:rank1-unconditional`, `prop:finite-support-ghost`)**: exact vanishing of `f_j * (1_{A_p} - 1_{B_p})` for `d = 1` (`n = 1, 12`), `d = 2` (`k = 3` windows, `n = 12, 30`), `d = 3` (`k = 2` windows, `n = 12`), `H = Z/6Z x Z/4Z` (`k = 2`, `n = 12`), and finite-support binary ghost on `Z x Z/6Z` (`k = 2`).
4. **Multi-factor boundary example (`Phi_5 * Phi_6` on `Z/30Z`)**: single-orbit `Q_5` and simple combinations `Q_5 +- shift(Q_6)` achieve support size 12.

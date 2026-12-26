# Verification for agreement without communication under exact coarse projections, multi-modulus marginals, and zero-delay sequential protocols

`verify_modular_sequential.py` replays all exact rational checks and numerical bounds cited in the chapter, using only the Python 3 standard library (`fractions.Fraction`, `io`, `math`, `os`, `sys`). All non-exact decimal expansions ending in `...` are exact truncations.

It verifies:

1. Theorem 1 and Example `ex:three-state-wc`: 3-state law `q = (0.8, 0.1, 0.1)` with binary projection `mu = (0.8, 0.2)`, giving `H(Y) = 0.500402... < H(X) = 0.639031... < ln(2) = 0.693147...` and critical cover number `W_c = 4.02636145...`; and the exact rational `n = 2` fiberwise top-up sandwich (`W = 2`, `eps_2 = 1/4`, `eps_1 = 0`), giving `1.80000 (exact) <= 1.93376... <= 3.05604...`.
2. Theorem 2, Remark `rem:crt-verif`, and Proposition `prop:two-prior-contrast`: exact rational 3-way northwest-corner greedy coupling on `Z/30Z = Z/2Z x Z/3Z x Z/5Z` (support size `8 <= 2 + 3 + 5 - 2`, exact marginals, and `beta`-norm bound across `beta` in `{0.2, 0.5, 2/3, 0.85}`); exact rational multi-scale coupling on `Z/6Z = Z/2Z x Z/3Z` (`W = 2`, `eps = 1/4`, `eps_1 = eps_2 = 1/10`, `1.92259... <= 5.25161...`); and the two-prior zero-rate subtraction witness.
3. Theorems 3 and 4: exact Kraft equality and rate `(1/2) H(q_7) = (5/4) ln(2) = 0.866433... < 0.898676... = (1/2) H_{2/3}(q_7)` for the non-uniform 7-outcome nested parity-cube law `q_7 = (1/4, 1/4, 1/4, 1/16, 1/16, 1/16, 1/16)`; exact algebraic identity `1 - C^2 (1/a^2 + 1/b^2) = (sigma - 1)^2 (2 sigma^2 + 4 sigma + 1) / (sigma + 1)^2 > 0`; strict binary triangle gap across `theta` in `{0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5}`; fair-bit bounds `0.346573... < 0.534799... <= delta_tri(1/2) <= 0.585846... < 0.586749...` with asymmetric algebraic root `a_* = (1 + sqrt(17)) / 8 = 0.64038820...` (`r_0(a_*) = 0.262621...`, `r_1(a_*) = 0.294951...`); and delay-4 threshold checks for `(7, 36)` and `(11, 100)`.

## Replay

Run from this directory (single-threaded, pure Python 3 standard library, under 0.2 seconds, under 20 MB peak memory):

    python3 -B verify_modular_sequential.py --check

The output must match `verify_modular_sequential.txt` byte for byte.

## SHA-256

- `verify_modular_sequential.py`: `ea375cfe5a472144331590040abc620a2fc7859d606ee8caae51d68345ed9253`
- `verify_modular_sequential.txt`: `4fb12431297a165656b563936377f3073f073fb7c709edc1dda01066246ae4b5`

## Trust boundary

All theorems and propositions in the chapter are proved analytically in the text. This script provides exact rational and numerical verification for every finite example and numerical bound reported in the chapter.

# Verification for partner extensions, Arimoto--Rényi less-noisy orders, and marginals modulo prime powers

`verify_partner_renyi.py` replays all exact rational/integer checks and high-precision (`Decimal`, 60 digits) numerical checks cited in the chapter, using only the Python 3 standard library (`fractions.Fraction`, `decimal.Decimal`, `itertools`, `math`).

It verifies:

1. Theorem 1(b): coupled zero-increment MAP witness on prior (4/5, 1/5) with constant X and Y = BSC(1/4), showing fixed-prior increment 0 versus 2-outcome partner increment 1/10.
2. Theorem 1(c): exact 3 x 3 circulant family K = (1/3) circ(2, 1, 0) versus L_t = t K^T + ((1 - t)/3) J_3, including the stochastic garbling K M_{1/2} = L_{1/2}, the 3-action payoff G = 3 K^T giving value advantage (2t - 1)/3, exact enumeration of all 9 vertices of K's MAP hyperplane arrangement in the 3-simplex (all 9 giving exact difference 0 at t = 2/3), strict failure (2/7)(t - 2/3) at q_0 = (4/7, 2/7, 1/7), the 3-outcome ray-projection partner E giving gap -1/72 at t = 3/4, and the interior directional Fisher-information violation F_K(p; v) - F_{L_{2/3}}(p; v) = 87/19 - 14/3 = -5/57 < 0 at p = (1/30, 28/30, 1/30) along v = (1, 1, -2).
3. Theorems 2 and 3: strict 4-way separation 2p < eps_2(p) < 4p(1 - p) < h_2(p) and the exact algebraic identity for p in {0.01, ..., 0.49}; the core reduction identity D - 4 S_0 (S - S_0) = (1/4) s delta^2 (1 - s) (w^2 - 1) across a grid of (p, a, b, rho); 60-digit `Decimal` verification of C_1(alpha, p) < 0 and Delta(r) < 0 for alpha in {1.1, 1.3, 1.5, 1.7, 1.85, 1.95} inside the non-asymptotic threshold; the critical root alpha_* = 1.5782162189 of (alpha + 1) 2^(1/alpha) = 4; and BISO mixture linearity.
4. Theorem 4: exact integer unimodular factorization P A Q = diag(1, 1, 1, 2) (det P = det Q = -1, det A = 2) for the 4-element 3-bit even-parity support {000, 011, 101, 110}, and exact row-elimination enumeration over x_3 in Z/p^k Z giving |ker(A mod 2^k)| = 2 (k = 1, 2, 3) and |ker(A mod p^k)| = 1 (p in {3, 5}).

## Replay

Run from this directory (single-threaded, pure Python 3 standard library, under 0.2 seconds, under 20 MB peak memory):

    python3 -B verify_partner_renyi.py --check

The output without `--check` (or with `--check`) must match `verify_partner_renyi.txt` byte for byte.

## SHA-256

- `verify_partner_renyi.py`: `3fdd9a7a823033478ceb16b5ab5d8a7be2e8f12eea42d597ead18e11e733f4db`
- `verify_partner_renyi.txt`: `740a916b7a28f9f1dafc5d084d1af56f9959ae4b8435e8d23bfd6255632bc488`

## Trust boundary

All theorems and lemmas in the chapter are proved analytically in the text. This script provides exact rational/integer verification for all finite witnesses and 60-digit `Decimal` verification for the transcendental breakdown witnesses on alpha in (1, 2).

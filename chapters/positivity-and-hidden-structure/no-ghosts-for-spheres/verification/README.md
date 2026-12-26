# Verification for the no-ghosts-for-spheres chapter

`verify_spheres.py` runs exact-arithmetic checks (pure Python standard library, `fractions.Fraction`, single-threaded and deterministic, zero external dependencies) covering the finite identities and examples cited in the chapter:

1. Gegenbauer and Chebyshev reproducing-kernel sum identities (including the `n = 2` limit `U_s = C_s^{(1)}`) and `C_s^{(n/2)}(1) = C(n+s-1, s)` over `Q` for `2 <= n <= 9`, `1 <= s <= 7` (56 pairs).
2. Exact middle-catalecticant inverse kernel `K(a, b) = B^{-1}(ev_a, ev_b)` matching the homogenized Gegenbauer kernel, plus the Bombieri norm identity, for 12 pairs `(n, s)` with `2 <= n <= 5`, `1 <= s <= 4`.
3. Laplacian contraction identity `prod_{k=2}^s 2k(2k+n-2) = ((2s)!/2) B_{n,s} (N/n)` over `Q` for `2 <= n <= 11`, `1 <= s <= 7` (70 pairs), plus 7 direct operator checks at `x_1^2`.
4. Binary radius identity `r^{2s} = 2^{2s} / ((s+1) C(2s, s)) = B_{2,s}` for `1 <= s <= 12`.
5. Explicit non-real `SO(n, C)`-boosted tight decompositions (`cos a = 5/4`, `sin a = 3i/4`) with non-real `2s`-th roots of unity: rotated hexagon `(2, 2)` over `Q(i, sqrt(3))`, rotated octagon `(2, 3)` over `Q(i, sqrt(2), sqrt(3))` with a primitive 6th root of unity, and rotated icosahedron `(3, 2)` over `Q(i, sqrt(5))`. Verifies exact polynomial identity, `det(Q) = 1`, `K(b_i, b_j) = B_{n,s}^{-1} delta_{ij}` (scaled by `norm^4` for unnormalized icosahedron vectors), real symmetric Gram matrix `M`, `M^2 = (N/n) M`, and constructive recovery `Q_rec = (n/N) A R^T = Q`.
6. Classical tight spherical `(2s+1)`-designs:
   - `E_7` (`n = 7, s = 2, N = 28`): 28 vectors in `Q^8` orthogonal to `(1^8)` (all 330 quartic tensor entries), plus `q_7^2 = (1/12) sum_{j=1}^7 (x_j +- x_{j+1} +- x_{j+3})^4` (indices mod 7) on all 210 quartic monomials in 7 variables (`B_{7,2} = 3/4`, weight `1/12`).
   - `E_8` (`n = 8, s = 3, N = 120`): 120 antipodal pairs of integer vectors of squared norm 8 (all 1716 sextic tensor entries, `B_{8,3} = 8/15`, weight `1/960`).
7. Obstructions and edge cases: fake PSD matrix `M_+ = (1/2)(I_3 + J_3)` for `(2, 2)`, Gegenbauer polynomials for `(3, 3)`, `(5, 3)`, `(4, 2)`, rationality obstructions (`3/4`, `3`, and `1/125` are not rational squares), tight candidate parameters for `3 <= n <= 30` and `2 <= s <= 6`, and exact complex rank-3 / rank-4 decompositions of `q_{1,1}^2` over `Q(i, sqrt(3))` and `q_{1,1}^3` over `Q(i, sqrt(2))`.
8. The `s = 2` real PSD-rank bridge constants for `d = 2, 3, 7, 23` and explicit rank-1 PSD factorizations of `J_3 + 3 I_3` (rank 2) and `J_6 + 4 I_6` (rank 3).

## Replay

Run from this directory (Python 3.13, under 1 second):

    python3 verify_spheres.py --check

The output without `--check` must match `verify_spheres.txt` byte for byte.

## SHA-256 hashes

- `verify_spheres.py`: `bd896ba15c4d41fcec322f83f7182852e5823709fa6c0b69d72c01c421bb55a9`
- `verify_spheres.txt`: `1e20a22e7770e0340e45c9aadde18fb7ad2fc7529ada67c54b82623387fe7afe`

## Trust boundary

These checks certify exact identities on the finite enumerated cases above; they do not prove the general analytic theorems (proved in the chapter text) or any imported classification result. The trusted boundary is Python 3 arbitrary-precision integer and `fractions.Fraction` arithmetic.

# Verification of finite witnesses, strong amalgamation, and nerve homology

`verify_homotopy_algebras.py` uses only the Python 3 standard library (`collections`, `itertools`, `pathlib`, `sys`), runs single-threaded with zero randomness, uses exact integer and finite-field arithmetic throughout (no floating point), and reproduces `verify_homotopy_algebras.txt` byte-for-byte in about 1.3 seconds and under 27 MB of memory.

## What each section certifies

- **Section 1 (constant-free theory `T_{f,d}`):** Verifies the identities `d(x,x,y) = x` and `d(f(x),x,y) = y` on the two-element model `M_2` and the three-element non-discriminator model `M_3'` (`d(2,3,4) = 2`), checks that the global discriminator fails to embed `M_3'`, and checks that the piecewise coproduct (retaining `d_R` on `R^3`, `d_S` on `S^3`, and using the discriminator on mixed triples) satisfies both identities and embeds both `M_2` and `M_3'`.
- **Section 2 (idempotent bijections for finite nonzero rings):** Checks the bijection between `Idem(S)` and unital ring maps `R x R -> S` extending the diagonal for `R = Z/4Z` and `S = Z/4Z x F_2` (`4` idempotents, `4` valid maps), and checks on `F_2 x F_2 -> M_2(F_2)` that the image `diag(1,0)` of a central idempotent is not central in `M_2(F_2)`.
- **Section 3 (non-reversed lattices and semilattices, and top-extension contraction):** Checks `|Hom_Lat(C_1, C_2)| = 2` (disjoint images, so Ore fails in `FinLat^{emb}` and `FinSLat^{emb}`), verifies `Hom_BLat(C_1, C_2) = Hom_BLat(C_2, C_1) = {}` (disconnectedness of `FinBLat^{emb}`) and uniqueness of `C_2 -> L` on `{C_2, C_3, C_2 x C_2, N_5, M_3}`, and checks naturality of `L -> L + {top}` on `FinLat` (`C_3 -> N_5`, `Aut(C_2 x C_2)`, `C_2 -> M_3`) and `FinSLat` (`V-fork -> C_2 x C_2`).
- **Section 4 (three-ring non-amalgamation obstruction):** For `n = 2, 3, 4`, constructs the unital algebras `A, B, C` of sizes `n^3, n^4, n^5` over `Z/nZ` (checking elementwise axioms on sampled triples for `n = 2` alongside exhaustive basis associativity, commutativity, and unitality for `n = 2, 3, 4`), checks closure of the non-unital subalgebras `A_0, B_0, C_0` of sizes `n^2, n^3, n^4`, checks that all basis-product structure constants lie in `{0, 1}` (no negation, so the same algebras are unital semirings), and verifies the chain identities `ux = y` in `B`, `xv = 0` and `yv = z != 0` in `C`.
- **Section 5 (functorial strong amalgamation for lattices and semilattices):** Uses BFS closure of principal ideals to check `F(B, C)` and `F_b(B, C)` on unbounded `(C_1; C_2 x C_2, C_3)` (`|F| = 10`), bounded `(C_3; N_5, M_3)` (`|F_b| = 9`), and bounded `(C_2; bot + C_2 x C_2, C_2 x C_2 + top)` (`|F_b| = 17`); checks the preimage identity `bar_g^{-1}(psi_g(I)) = I` (including the case `p in b \ a, q in c \ a`) and functoriality on `C_2 x C_2 -> C_2 x C_2 + top` (`|F| = 6 -> 7`), all `3` bounded embeddings `C_3 -> N_5` over `C_2` with `C = C_3` (`|F_b| = 5 -> 9`), `Aut(C_2 x C_2)` over `C_2` with `C = N_5`, and composition `C_2 -> C_3 -> N_5`. Also checks the meet-semilattice pushout universal property (against `C_3` and the `V`-fork), strong amalgamation, and injectivity on the non-topped base `A = V`-fork (`B = bot + V -> B' = bot + C_2 x C_2`, `C = C_2 x C_2`, `|push| = 5 -> 7`), and checks the bounded meet-semilattice pushout on `(C_2; C_2 x C_2, C_3)` (`6` filter pairs, `|push| = 7`).
- **Section 6 (finite-group strong amalgamation):** Checks the permutation-group action on `R_B x R_C x A_0` (faithfulness, homomorphism axioms, agreement on `A_0`, and `im(B) cap im(C) = im(A_0)`) for `S_3 -> S_4, D_6` (`|X| = 48`), `Z/2Z -> S_3, D_4` (`|X| = 24`), and `Z/3Z -> A_4, S_3` (`|X| = 24`).
- **Section 7 (finite-field sieves `J_k`, non-Ore circle, and universal automorphism truncation):** Checks category axioms, terminality of `(k, 0)` in `F_k / *`, exact mod-`p` nerve homology in degrees `0, 1, 2`, integer Smith normal form invariant factors of `H_1`, and nonexistence of a `k`-fold covering section for `J_2` on `[2, 4]`, `[2, 4, 8]`, `[2, 4, 6]`, `[2, 4, 12]`, for `J_3` on `[3, 6]`, `[3, 9]`, and for `J_5` on `[5, 10]`; checks the `4`-object circle nerve (`H_*(F_2) = [1, 1, 0]`, `H_1 = Z`, no `C_2` section); and checks the truncation of `FinSet_{>=1}^{inj,op}` to sizes at most `3` with `a = 2, H = Z/2Z` (`H_*(F_2) = [1, 1, 1]`, `H_*(F_3) = [1, 0, 0]`, `H_1 = Z/2Z`, no `C_2` section).
- **Section 8 (Cantor-space partition step and matrix reduction):** Checks symbolically that the path-length-`3` composite `h = h_3 o h_2 o h_1` is a bijection on the `8` pieces with exact inverse images yielding `N(g) = 2 -> N(g') = 1`, and exhaustively verifies that all `7`, `265`, and `41503` binary adjacency matrices with no zero row and no zero column for `|E| = 2, 3, 4` reduce to the identity under the Case A and Case B rules.

## Scope limits

All general theorems, infinite categories, arbitrary characteristics `n >= 2`, higher homotopy groups, and Fraisse-limit arguments are proved in the chapter text; no proof in the chapter relies solely on this script, which checks finite witnesses, concrete truncations, and the `|E| <= 4` matrix reduction. No formal kernel-checked proof is included.

## Replay commands

Run from this directory (`verification/`):

    python3 -B verify_homotopy_algebras.py > verify_homotopy_algebras.txt
    python3 -B verify_homotopy_algebras.py --check

The `--check` command must exit `0` and print `CHECK OK: regenerated output matches verify_homotopy_algebras.txt byte-for-byte.`

## SHA-256 checksums

- `verify_homotopy_algebras.py`: `4902b5a775904fdc3683664db7a4f9bcefa83f6df82176e0e7819665a46280cd`
- `verify_homotopy_algebras.txt`: `e9738af4724e98ddfb2993a6c42358cd53d232748c19d185c378c22411bde251`

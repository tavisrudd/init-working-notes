# Verification bundle

`verify_centralizers_copies.py` is a self-contained, deterministic, single-threaded, pure Python standard-library script with no randomness, timestamps, or external dependencies. No proof depends on it; it independently cross-checks the finite enumerations, identities, tables, and witnesses in the chapter.

## Sections checked

1. **Magma K and clones E_q (q = 1, 2, 3, 4, infinity):** Backtracking enumeration of Hom(K^m, K) for m = 1, 2, 3 (counts 5, 8, 13 matching E_infinity); inductive pp-formula for e_{1,...,m} over {e_1, e_12} on all 81 (m = 3) and 243 (m = 4) tuples; 0/13 single Skolem witnesses in E_infinity^(3) and absence of g*; exact |T_r(E_q^(m))| counts for E_infinity, E_2, E_3; max in Cent(E_1) \ Cent(E_2); and verification of all 162 = 2 * 3^4 maps in T_3(E_4^(4)).
2. **Post's lattice:** All 38 base clones (30 non-family plus 8 limit clones); all 25 Boolean pp-clones (25 distinct Cent_{<=3} signatures) and generator-containment checks for their exact Galois involution pairing (9 two-cycles and 7 fixed points, with 5 multi-element classes) on arities at most 3; the unique Boolean 3-NU operation t_2 and all 4 Boolean Mal'cev operations (union equals xor equals 11 clones; Pixley gives 6 clones; m_0 and m_1 give 4 clones); and the point-separation proof of e(C) <= r tested on 10 non-generator operations across R_2, S_0^n, S_02^n, S_01^n (including the constant map 1), and S_00^n.
3. **Minimal three-element (1, infinity, infinity, infinity) clone:** Closure of the 10-element monoid U; |C^(1..4)| = 10, 19, 32, 53; |Cent^(1)(U)| = 1 and |Cent^(2)(U)| = 2 (using idempotence forced by c_0, c_1, c_2 in U); and exact phantom checks at (r = 2, m = 3) (19,776 checks over all of C_{<=2}) and (r = 3, m = 4) (152,216 checks over generators of D_3).
4. **3-NU centralizer bounds:** Decision-list sharpness for k = 2, ..., 5; Fact 1 (no 2- or 3-box proper partition of A x B for |A|, |B| in {2, 3}); Fact 2 (exact 2-box partitions of L-shapes); Case A and Case B contradiction checks; all 36 tight 3-box partitions of {0,1,2}^2 contradicted by 3-NU alone (0/729 3-NU operations admit an essentially binary homomorphism); independent brute-force cross-check over all 19,683 binary operations for the median on {0,1,2} (finding pi_1 and 0 essentially binary homomorphisms); and the k = 4 witness ({0,1}^2, maj x maj) verified on all 4,096 triples.
5. **Finite groups G(4,374), order-1,458 obstruction, and Q_8:** Associativity of P on all 81^3 = 531,441 base triples; automorphism c on all 81^2 = 6,561 base pairs; structural counts |P| = 2,187, |Omega_1(P)| = |Z(P)| = 81, |Z(G)| = 3, |C_P(c)| = 9, |inv_c(P)| = |Cl(c)| = 243; non-commutation of inv_c(P) \ {1} with C_G(c) \ <x, w>; full sweep of u(c) = c endomorphisms (26,244 automorphisms and 72,171 non-automorphisms); homomorphism checks on all 162^2 = 26,244 coset-representative pairs for the unary generators (with g_q and g_hc tested on `product(gens, repeat=4)`, without `1`) and Case-C pp-formula over C_{<=3} (27 x 81 pairs); the order-1,458 quotient obstruction s(x) = y_1, u'(y_1) = z_1 (162^2 pairs); and Q_8 (|Aut| = 24, |non-Aut| = 4 all into Z(Q_8), |Hom(Q_8^2, Q_8)| = 208, binary witness for c(Q_8) = 2, and explicit phantom in T_1(Q_8^(2))).

## Replay command

Run from this directory (Python 3.13.18; runtime ~2.6 s, peak RSS ~17 MB):

```sh
python3 -B verify_centralizers_copies.py --check
```

Expected stdout: `CHECK OK: 2225 bytes exact match` with exit status `0`.

## Checksums (SHA-256)

- `verify_centralizers_copies.py`: `b2797604ee5a4d52f5cd87805438d97f58d574ea0eb1f6d0976e85f94ac155ce`
- `verify_centralizers_copies.txt`: `7095f3f7d6aee2da955c8efdd0ccdc735560616ca4dc370a63b97d28135c1857`

## Trust boundary

The finite checks do not replace the all-arity analytical proofs in the text (for example, Cent_{<=3} signature and generator-containment checks on Boolean clones do not substitute for the all-arity proofs of Proposition on 25 Boolean pp-clones, and finite checks at r = 2, 3 do not substitute for general-r phantom proofs). Python's standard library and the CPython interpreter lie inside the trusted boundary.

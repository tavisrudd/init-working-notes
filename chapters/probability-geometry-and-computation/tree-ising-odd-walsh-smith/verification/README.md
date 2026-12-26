# Verification for exact local Smith invariant factors and dyadic branching of tree Ising odd-Walsh interfaces

`verify_tree_snf.py` performs all exact rational/integer Smith normal form, rank, valuation, matrix-factorization, and small-matrix real condition-number checks cited in the chapter, using only the Python 3 standard library (`fractions.Fraction`, integer arithmetic, and a self-contained Jacobi eigensolver). Every integer Smith normal form call explicitly certifies $U M V = S$, $|\det U| = |\det V| = 1$, and the diagonal divisibility chain $d_1 \mid d_2 \mid \cdots \mid d_r$; every Jacobi eigenvalue decomposition certifies orthogonality and matrix reconstruction to relative error $\le 10^{-12}$.

It verifies:

1. Exterior-power multiplicative majorization, scale-invariant Plücker $L^2$ height $h_2(\Lambda^2 M) = \frac{1}{2}\log 3$ on the $2 \times 3$ matrix with rows $(2, 4, 6)$ and $(4, 14, 18)$ (invariant under scaling by $7$), and the Hadamard $H_2$ witness $d_2 = 2 > \sqrt{2} = \sigma_1$.
2. Exact odd-Walsh matrix factorizations $H_{\mathrm{odd}}^\top H_{\mathrm{odd}} = 2^{s-1} I$, $N = 2^{-(s-1)} \widetilde{N}_{\mathrm{cfg}} H_{\mathrm{odd}}$, and $B = 2^{-(s-1)} \widetilde{N}_{\mathrm{cfg}} D_Z^{-1} H_{\mathrm{odd}}$; good-prime invariance at $p = 13$ and denominator-prime cancellation at $p = 5$ on the $4$-leaf caterpillar; and denominator-prime rank drops (zeros of $Z$ modulo $p$) on the $3 \times 2$ open-boundary planar strip at $t = 1/2$ across $p \in \{3, 5, 7, 13\}$.
3. Exact odd-prime $p$-adic Smith exponents $\{0\} \cup \{v_p(1 - t_e^2) : e \in E(T)\}$ and full rational rank $|V(T)|$ on $K_2$ ($s = 2$), the tripod ($s = 3$), the $K_{1,4}$ star ($s = 4$), the $5$-leaf trivalent caterpillar ($s = 5$, rank $8 = 2s - 2$), and the $5$-leaf degree-$(4,3)$ tree ($s = 5$, rank $7$).
4. Exact $p = 2$ binary-matroid branching formula $v_2(\Delta_{k+1}(N)) = \min_{|J| = k}(\sum_{e \in J} w_e + k - r_{\mathbb{F}_2}(J))$ on the uniform-$1/3$ tripod (plus the non-integral cubic entry $-1/18$ and $2$-adic exponents $(-1, 0, 0, 0)$ of $B$), the $6$-vertex uniform-$1/3$ topology contrast between $K_{1,5}$ and the $4$-leaf caterpillar (compared with the topology-independent full-vertex correlation matrix $M_{V,V}$), the $\{3, 3, 3, 5, 5\}$ edge-weight permutation witness on the $4$-leaf caterpillar, and non-uniform instances on the $4$-leaf caterpillar, $K_{1,4}$, and the $5$-leaf degree-$(4,3)$ tree.
5. Both tripod decoupling families for $1 \le m \le 5$: $t_1(m) = (5^m - 1)/(2 \cdot 5^m - 1)$ with $5$-adic Smith exponents $(0, 0, 0, m)$ and $\kappa_2(B(m)) \to (275 + \sqrt{72489})/56 \approx 9.718532$, and $t_1(m) = 1/(5m + 2)$ with $5$-adic Smith exponents $(0, 0, 0, 0)$ and growing $\kappa_2(B(m))$.

## Replay

Run from this directory (single-threaded, pure Python 3 standard library, about 1.1 seconds, under 25 MB peak memory):

    python3 verify_tree_snf.py --check

The output without `--check` (or with `--check`) must match `verify_tree_snf.txt` byte for byte.

## SHA-256

- `verify_tree_snf.py`: `39f820cb94df0b3c4394e8a3af62c7ad657f5f0f009e7ff7df9fdce4fb9e7047`
- `verify_tree_snf.txt`: `22d14cbf13daa033301adf10d0b9102a6f4002e2c386a77e77548dabd1e9e593`

## Trust boundary

All propositions, theorems, and lemmas in the chapter are proved analytically in the text. This script provides certified exact rational/integer checks of the finite examples and double-precision Jacobi condition-number evaluations (certified to relative reconstruction error $\le 10^{-12}$, not interval arithmetic) for the numerical values quoted in the examples and Table 1.

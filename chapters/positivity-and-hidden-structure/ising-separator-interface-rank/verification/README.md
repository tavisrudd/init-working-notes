# Verification for the ising-separator-interface-rank chapter

`verify_interface_rank.py` runs deterministic checks (pure Python 3 standard library, single-threaded, fixed seeds specified in the script, zero external dependencies) covering the finite exact-arithmetic instances, modular-rank certifications, and numerical cross-checks cited in the chapter:

1. **Section 1 (Planar full odd-Walsh rank and majority stars):**
   - `1a`: Planar bipartite grids of maximum degree at most four with couplings invariant under horizontal translations (labelled “Translation-inv” in the transcript), of size $s \times L$ (mirror $s \times (2L+1)$, including vertical bonds on column $L$) for $(s, L) \in \{(1,1),(2,1),(3,3),(4,5),(5,9),(6,17)\}$, certifying $\mathrm{rank}(B_A) = 2^{s-1}$ and row-$0$ rank $\min(s, L)$ mod $p = 10^9 + 7$.
   - `1b`: Exact `Fraction` $3 \times 2$ grid on $A$ with three separator leaves along one column: $\mathrm{rank}(B_A) = 4/4$, outer-face $\mathrm{rank}(B_{A_{\mathrm{out}}}) = 3/4$, and exact normal vector `[0, 287847000/7243350209, 0, 1]`.
   - `1c`: Nested-cycle planar triangulations mod $p = 10^9 + 7$: $s = 5$ ($|A| = 16$, exact minimum possible) hits $16/16$, and $s = 6$ ($|A| = 37$) hits $32/32$.
   - `1d`: Exact `Fraction` verification of the closed-form multilinear Bogoliubov entries $[u_{[p,q)}] U_{pq}$ and $[u_{[p,q)}] V_{pq}$ for all 20 ordered pairs $(p \ne q)$ at $s = 5$, plus a finite-shift cross-check (shift $\delta = 10^{-9}$, relative tolerance $10^{-7}$) of the opposite limiting values of $(1 - r_0 r_{s-1})V_{0,s-1}$ and $(1 - r_0 r_{s-1})V_{s-1,0}$ for $s = 2, 3, 4, 5$.
   - `1e`: Floating-point cross-checks (Jacobi eigendecomposition `sym_eig` and recursive Pfaffian `pfaff`): Bogoliubov $T_{xy}$ eigenvalues versus the $2^s \times 2^s$ Walsh transfer-matrix spectrum at $s = 3, 4$ (tolerance $10^{-11}$, observed max error $2.22 \times 10^{-16}$), and the Bogoliubov--Pfaffian formula for unsigned magnitude $|c_{\mathrm{med}(I), I}|$ (invariant under the odd-site gauge flip and eigenvector phase) versus Walsh eigendecomposition across all 4 odd $I$ at $s = 3$ (tolerance $10^{-6}$, observed $4.86 \times 10^{-15}$) and all 16 odd $I$ at $s = 5$ (tolerance $10^{-6}$, observed $9.66 \times 10^{-9}$).
   - `1f`: Exact `Fraction` top odd Walsh coefficients of $\mathrm{Maj}_{2m+1}$ for $k = 1, 3, 5, 7$: $1, -1/2, 3/8, -5/16$.

2. **Section 2 (Hub-separated $s$-wheel anomaly):**
   - `2a`: Exact `Fraction` verification on the $s = 4$ Apollonian wheel ($|A| = 9$): zero 3-body terms in $\mathrm{artanh} g$, exact rank $7/8$, right null vector unique up to scale $[0,0,0,0,c_0,c_1,c_2,c_3]$ with exact ratios $c_0/c_2 = \tanh(2\theta_0)/\tanh(2\theta_2)$, $c_1/c_3 = \tanh(2\theta_1)/\tanh(2\theta_3)$, exact rational check of $\rho^2\approx 1.5439679131$, and exact vanishing of all 5 non-matching even coefficients of $(c \cdot \sigma) g$.
   - `2b`: With $t_i=\tanh\theta_i$ and $c_{\mathrm{dir}}=c\prod_{i=0}^3(1-t_i^2)$, exact rational verification of $(c_{\mathrm{dir}} \cdot \sigma)\tanh(x + y) = (\cosh 2x - \cosh 2y)\prod_{i=0}^3 (1 - t_i^2)$ on all 16 states.
   - `2c`: Mixed-sign (antiferromagnetic) $s = 4$ hub-separated wheel with an extra sector vertex ($|A| = 10$): exact `Fraction` rank $7/8$ with the identical null-vector law.
   - `2d`: Three hypothesis-breaking $8/8$ witnesses mod $p = 10^9 + 7$: no hub, extra vertex touching $\{h,s_0,s_2\}$, and product of the spins at vertices 1, 2 and 3 of $A$ in the script.
   - `2e`: Exact `Fraction` check at $s = 6$ for $t = (2/5, 1/3, 3/7, 1/4, 2/7, 3/5)$: the scaled odd annihilator $f_* = \tau(\sinh 2x - \sinh 2y)\prod(1-t_i^2)$ is nonzero, orthogonal identically over $\mathbb{Q}$ to all 6 single spins $\sigma_i$ and all 25 products $\sigma_I g$ with $|I|$ even, $|I \cap E| < 3$ and $|I \cap O| < 3$, and the 13 spanning functions $\{\sigma_i\} \cup \{g\} \cup \{\sigma_i\sigma_{i+1} g\}$ have exact rank $13/32$ over $\mathbb{Q}$. A separate check uses an explicit $s = 6$ hub-separated Apollonian wheel graph ($|A| = 13$) attaining rank $13/32$ mod $p = 10^9 + 7$.

3. **Section 3 (Outer-face degree-filtered rank and pure spinors):**
   - `3a`: Exact `Fraction` verification of the Cartan pure-spinor quadratic equation on planar $C_4$ with chord ($0$), planar wheel $W_4$ ($0$), and $K_4$ with all four vertices marked ($64/35 > 0$). The graph $K_4$ is planar but has no embedding with all four vertices on the outer face. The script also gives exact operator checks for the cyclic shift $T = \sigma_1^x F_T$ on the even sector of $N = 4$ and the vertex-merge $\Phi_{12}$ intertwiners on all $N = 3$ basis states.
   - `3b`: Degree-filtered outer-face ranks mod $p = 10^9 + 7$ on disc-planar ferromagnetic and mixed-sign graphs for $s = 3, 4, 5, 6$ (odd and even parities, matching $d_k(s)$ exactly), plus centered boundary-pair Walsh rank $\binom{s}{2}$ (quotienting out the constant vector $\mathbf{1}$ via coordinate $0$, which gives the identical dimension $\dim(W/\mathbb{C}\cdot\mathbf{1}) = \dim(W) - 1$ as subtracting the unconditional mean since $\mathbb{E}[1] = 1 \ne 0$, cross-checked against `rk_d2 - 1`). All four test graphs are explicitly disc-planar (verified by inspection of the boundary cycle and noncrossing interior chords/vertices) with $S$ and $A_{\mathrm{out}}$ on $\partial D$.
   - `3c`: Exact `Fraction` evaluation of the $s \times 2$ matching sharpness witness for $s = 3, 4$, confirming $B[\chi_R, \chi_Q] = \delta_{R,Q}\prod_{i\in R} t_i$ for all pairs $(R, Q)$ and exact rank $d_k(s)$ for every $0 \le k \le s$.
   - `3d`: Disc-planar interleaved outer-face $A_{\mathrm{out}} \cup S$ at $s = 4$: the example with two adjacent interior vertices has rank $8>4$. A separate example with one interior hub and its own weights has rank $7$. Both ranks use just the eight observed boundary spins.
   - `3e`: Exact `Fraction` mixed-sign outer-face $A \cup S \cup B$ ($s = 3$) confirming $(M^{-1})_{AB} = 0$ and zero linear Schur-complement residual, plus the $s = 4$ outerplanar caterpillar attaining $\mathrm{rank}(M_{AB}) = 4/4$.

4. **Section 4 (Connected trees versus odd-subset incidence graphs):**
   - `4a`: Exact `Fraction` connected trees at $s = 2$ ($2/2$, with edge $s_1 \sim s_2$), $s = 4$ (rank $6 = 2s - 2$ in dimension $8$, also after the tested subdivision to $|A| = 8$), and the $s = 5$ equal-coupling ($t = 1/20$) binary caterpillar (rank $8 = 2s - 2$ in dimension $16$).
   - `4b`: Exact `Fraction` incidence graph of 8 odd subsets at $s = 4$, attaining rank $8 = 2^{s-1}$.

## Replay

Run from this directory (Python 3.13, under 4 seconds):

```sh
python3 -B verify_interface_rank.py --check
```

The output without `--check` matches `verify_interface_rank.txt` byte for byte.

## SHA-256 hashes

- `verify_interface_rank.py`: `23ec7957d9e6b6ae78f5f63349730ee415b749fe9b356a5d01eb1fd13f8d5005`
- `verify_interface_rank.txt`: `ef452c03cbb3b683779b010177467ef86248603708f238fd1daadb7e6b9ef024`

## Trust boundary

In the transcript a display such as `8/8` reports rank 8 in dimension 8. Comparisons use the rank, the first number.

The chapter proves the general bounds analytically. The finite checks supply the wheel and interleaving witnesses and the nonlinear boundary example. The script certifies finite instances only. Modular division requires an invertible denominator. Check `3b` also rejects loops and repeated edges. Working modulo $p = 10^9 + 7$ gives $\mathrm{rank}_{\mathbb{Q}} \ge \mathrm{rank}_{\mathbb{F}_p}$, and every modular rank reported equals the proved upper bound or ambient dimension. Checks `1d` (finite shift $10^{-9}$, tolerance $10^{-7}$) and `1e` (Jacobi eigendecomposition, tolerances $10^{-11}$ and $10^{-6}$) use floating-point tolerances as cross-checks only; they do not support any asymptotic theorem.

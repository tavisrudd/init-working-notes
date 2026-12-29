# Verification for Paley, Conference, and Symmetric-Design Distance Kernels

`verify_paley_kernels.py` performs the exact symbolic, algebraic, matrix-level, and exhaustive combinatorial checks cited in the chapter, using single-threaded, deterministic Python and SymPy.

It verifies:

1. Exact symbolic identities for conference double covers (Taylor graphs): eigenvalues $\lambda_0,\dots,\lambda_3$, the four-term full-interval clique-cover identity and $q_c < q_{\mathrm{bd}}(\rho)$ gap polynomial for $\rho\ge 4$, the cocktail-party cover identity with positivity for all $\rho\ge 4$ and asymptotic obstruction for $d\ge 2$, the sharpened copositive bound $B_2(q_c)-B_1(q_c)>0$, critical equation $1-\rho^2 q^2+2q^3=0$ and $B_2(1/\rho)=1+\rho/(2-\rho^{-3})$, the exact $\ell_1/\ell_2$ threshold $R_{\mathrm{cp}}$, and the first-threshold identities for $c_0(q)$, $f_2''(q)=2\rho^2-6q$, and $f_2(q_{\mathrm{hi}})=s(4s-1)(4s+3)-q_{\mathrm{hi}}^3$.
2. Exact matrix certificates in $\mathbb{Q}(\sqrt{p})$ for Paley($13$) ($28\times 28$ star matrix) and Paley($17$) ($36\times 36$ projected-edge matrix), the Paley($25$) subline $K_6$ and coherent cocktail party $K_{2,2,2,2}$ (three $\{a,2a\}$ pairs of nonsquares on the $+1$ side with $(\infty,+)$ and $(0,-)$), and exhaustive absence of any coherent $K_{10}\setminus 5K_2$ in Paley($49$).
3. Exact backtracking for Paley clique numbers and floating-point comparisons across all $115$ primes $p\equiv 1\pmod 4$ with $13\le p<1500$: $B_1(q_c)$ and $B_2(q_c)$ exclude $90/115$, $B_2(1/\rho)$ excludes $91/115$ (adding $p=101$), maximizing $B_2(q)$ over $(0,q_c]$ adds none, and the uniform non-asymptotic threshold sandwich passes on all $91/91$ qualifying primes, alongside representative $[q_1,q_2]$ values.
4. Exhaustive backtracking uniqueness of normalized symmetric conference matrices for $m=6$ ($2$ solutions, all descendant $C_5$) and $m=10$ ($72$ solutions, all descendant $L_2(3)$ with $\mu=2$), $\mathrm{QEC}(\Gamma(S))=\max(0,\rho-3)$, exact six half-cut embeddings of the icosahedron ($144$ pairs) and $J(6,3)$ ($400$ pairs), and the Taylor-graph parameter filter ($r\in\{0,1,2,4\}$ pass Krein; $r=10$ fails).
5. Petersen graph context: six five-cycle cuts giving $2\partial_P$ and $\langle J_{10}-2A_P,I_{10}+bA_P\rangle=10(1-3b)$.
6. Symmetric $(v,k,\lambda)$-design incidence graphs: exact spectrum symmetry; a double root with connected PSD interval for $(25,9,3)$, isolated points for $\mathrm{PG}(3,s)$ ($s=2,3,4,5$) and a return interval for $(96,20,4)$ ($f(1/5)=6/25>0$); absence of return points on $(7,3,1),(7,4,2),(11,5,2),(11,6,3)$; flag-vector and $K_{2,\lambda}$ biclique identities; exact $14\times 14$ and $22\times 22$ matrix decompositions on explicit $p=7$ and $p=11$ designs; full-interval $[0,q_{\mathrm{psd}}]$ proofs including an exact rational lower bound $c_0(q)>1/5>0$ for $(7,3,1)$ on $[0,q_*]$; failure of both sufficient criteria at $q=1/\sqrt n$ for $(15,7,3)$ and $(25,9,3)$; projective planes of orders $2\le n\le 8$; and the direct $f(1/\sqrt{n})<0$ and $q_+>1/\sqrt{n}$ inequalities for Hadamard designs ($n\ge 5$), Hadamard complements ($n\ge 3$), and projective-plane complements ($n\ge 3$).

## Replay

Run from this directory (single-threaded, Python 3.14.3 with SymPy 1.14.0):

```sh
uv run -q --no-project --with sympy python3 verify_paley_kernels.py --check
```

Without `--check`, stdout matches `verify_paley_kernels.txt` byte for byte.

## SHA-256

- `verify_paley_kernels.py`: `5f3af4fd7eb2db0cb824f49f3754875037a008f45dd64fc8720866150a452ad3`
- `verify_paley_kernels.txt`: `3ae049e881135a74834ad1c95006811b04feca7e22519df946bf23cce563fada`

## Trust boundary

Symbolic identities, exact rational/`Q(sqrt(p))` matrix checks, and backtracking enumerations rely on Python 3.14.3 and SymPy 1.14.0. The clique numbers are exact. The comparisons of $B_1,B_2$, the optimization of $B_2$ and the threshold calculations in the 115-prime sweep use floating-point arithmetic. The code uses bisection for the stationary point of $B_2$ and SymPy `nroots` for the cubics defining the representative threshold bounds. The script checks $y_{\mathrm{star}}-y_{\mathrm{low}}>0$ numerically at $m=14$. The chapter proves the inequality for all admissible $m\ge14$ by monotonicity. The auxiliary matrices for $p=13,17$ are exact. The code compares their endpoint coefficients numerically at 40 digits. For $(7,3,1)$ the displayed numerical minimum illustrates the separate rational bound $c_0(q)>1/5$. No machine-checked formalization (Lean) is included.

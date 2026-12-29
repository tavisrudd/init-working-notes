# Computational corroboration for `abelian-forced-product-converse`

All fourteen formal statements in this chapter are proved purely symbolically in the text. No theorem or lemma depends on `verify_r0_plus.py`. The script serves as an independent finite-domain corroboration.

## What `verify_r0_plus.py` checks

1. **Exact $U_3$-kernel rank check and exhaustive enumeration on $[0, 3]^3$ (exact integer/modular arithmetic):**
   - Verifies in exact $\mathbb{F}_2$ and $\mathbb{F}_3$ Gaussian elimination that the $85 \times 64$ $U_3$-Radon matrix on $[0, 3]^3$ has rank $56$ (nullity $8$), so the $8$ unimodular translates of the primitive $U_3$-atom span the full kernel over $\mathbb{F}_2$, $\mathbb{F}_3$, and $\mathbb{Z}/4\mathbb{Z}$.
   - Enumerates all $2^8 - 1 = 255$ nonzero elements over $\mathbb{F}_2$, all $3^8 - 1 = 6{,}560$ over $\mathbb{F}_3$, and all $4^8 - 1 = 65{,}535$ over $\mathbb{Z}/4\mathbb{Z}$.
   - Confirms the sub-$16$ parity/$2$-torsion dichotomy ($\mathbb{F}_2$: $8$ at support $14$, $0$ at $15$; $\mathbb{F}_3$: $0$ at $14$, $16$ at $15$; $\mathbb{Z}/4\mathbb{Z}$: $8$ of $2$-torsion at $14$, $16$ at $15$), the forced-product converse at support $16$ ($20$ over $\mathbb{F}_2$, $40$ over $\mathbb{F}_3$, $60$ over $\mathbb{Z}/4\mathbb{Z}$), and the gap at support $17$ (with $18$ switches of support $18$ over $\mathbb{F}_2$ and $\mathbb{Z}/4\mathbb{Z}$, and none at $17, 18, 19$ over $\mathbb{F}_3$).
2. **$d = 4$ even-dimension atom (exact integer arithmetic):**
   - Verifies that $(1 - X^u)\prod_{i=1}^4 (1 - X_i)$ has support $30$, values in $\{\pm 1\}$, and vanishing $U_4$-line sums.
3. **Matroid circuit threshold ($r = 2, 3$, exact integer arithmetic):**
   - Verifies the $d = 3, r = 2$ non-product switch of support $16$ with non-centrally-symmetric $x_2$-projection $\{0, 1, 3, 7\}$, and the $d = 4, r = 3$ coloop-factored switch (support $30$ over $\mathbb{Z}$ with two $\pm 2$ weights; support $28$ over $\mathbb{F}_2$).
4. **Convex-lattice-set attainment in $d = 4$ and barycentric identity (floating-point checks):**
   - Checks attainment of $|K_1 \setminus K_2| = 15$ on $U_4$ and on a non-unimodular rational frame $\{(2,0,0,0), e_2, e_3, e_4, (2,1,1,1)\}$ via a floating-point HiGHS linear program (`scipy.optimize.linprog` in `is_in_conv`), and numerically tests the barycentric identity for $d = 3, 4, 5$ with fixed seed `20261229`.

## Replay and certificate check

Run in this directory (`verification/`):

- Full run (Python 3 with `numpy` and `scipy`, ~0.5 s):
  ```sh
  uv run --with numpy --with scipy python3 verify_r0_plus.py
  ```
- Fast token check against the recorded output (`verify_r0_plus.txt`):
  ```sh
  python3 verify_r0_plus.py --check verify_r0_plus.txt
  ```
- Expected last line of full run: `ALL_CHECKS_PASSED`.
- Recorded hashes and check command: `verify_r0_plus.txt`.

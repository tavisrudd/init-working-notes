# Exact-rational verification for post-product support gaps

Every theorem and lemma in this chapter is proved completely by hand with no computer assistance. The script `verify_support_gap.py` provides independent exact-rational corroboration of the explicit witnesses and the small-dimensional shift-elimination systems.

**Checks.**

1. *Explicit $d = 3$ witnesses:* verifies in exact integer arithmetic that the stepped $8+8$ ghost $(1 + X_1) F_{S_3}(X)$ and the families $P_m^{\mathrm{even}}$ (half-support $2m+6$) and $P_m^{\mathrm{odd}}$ (half-support $2m+7$) for $m = 2, \dots, 12$ take values in $\{0, \pm 1\}$ and have vanishing $S_3$ line sums, covering all $n \in \{8\} \cup [10, 31]$.
2. *Small-multiplier census in $d = 3$:* exhaustively tests $Q \in \{-1, 0, 1\}^{[0, 2)^3}$ for $Q \cdot F_{S_3}$ (producing ghosts supported in $[0, 4)^3$), confirming $0$ solutions at half-$L^1$ norm $9$, $0$ solutions of total support in $\{17, 18, 19\}$, and $6$ binary solutions at half-support $10$ ($3$ modulo translation and global sign, algorithmically verified equal to the $S_4$-orbit of $(1 - X_2 X_3) F_{S_3}$).
3. *Exact-$\mathbb{Q}$ shift elimination at $d = 3$:* tests all $14 \times 14 \times 6 \times 8 = 9{,}408$ linear systems over $\mathbb{Q}$ for three $2$-boxes summing to an alternating $6$-cycle before and after distinct nonzero diagonal shifts, confirming $0$ non-degenerate survivors.
4. *Exact-$\mathbb{Q}$ shift elimination at $d = 4$:* tests all $2 \times 12 \times 6 \times 64 = 9{,}216$ symmetry-reduced linear systems over $\mathbb{Q}$ for three $3$-boxes summing to a corner-glued double $3$-cube $B_0^{(3)}$ before and after distinct nonzero diagonal shifts, confirming $0$ survivors.

**Commands**, run in this directory (Python 3 standard library):

- `python3 -B verify_support_gap.py` runs all four checks (about 8 seconds) and reproduces `support_gap.txt`.
- `python3 -B verify_support_gap.py --check` runs only the fast witness check (check 1 above, under 1 second).

**SHA-256 hashes:**

- `verify_support_gap.py`: `a21d921a2aa837a5d6304c33fc78d5ee7f53ab7e9b1abce0701f57994a22319e`
- `support_gap.txt`: `1bf6e5a65258fbd8d032db2eefa4868d3e9c9efa0e1041c8577fa657c95b6dd4`

# Verification for Isotypic Decomposition of Centered Kernel Alignment, Orthocentric Null Cones, and Antipodal Catastrophes

`verify_sn_cka.py` performs deterministic floating-point and exhaustive $S_n$-permutation checks of the explicit witnesses, identities, and closed-form formulas in the chapter.

It verifies:

1. Exact $S_n$-isotypic orthogonal decomposition $\mathcal{C}_n = V_{[n]} \oplus V_{[n-1,1]} \oplus V_{[n-2,2]}$, centered squared-norm Pearson correlation identity on $V_{[n-1,1]}$, Song et al.'s unbiased HSIC identity on $V_{[n-2,2]}$, and exact $S_n$-null mean and variance over all $n!$ permutations for $n \in \{3, 4, 5, 6, 7\}$ (Theorem `thm:sn-cka-moments`).
2. Exact $S_6$-permutation mean and variance of $\mathrm{CKA}_0 = \mathrm{CKA}^{(1)}$ and $[n-1,1]$-vs-$[n-2,2]$ channel separation ($\widehat{\mathrm{CKA}}_1 = 0$ identically, $\mathrm{CKA}_0 > 0.9999$) (Theorem `thm:pareto-alpha-family`).
3. All eight loopless $3$-edge injective multigraph sums on $\mathcal{Z}_6$ (Lemma `lem:eight-graphs`), exact $S_n$-null third moments over all $n!$ permutations for $n \in \{4, 5, 6, 7\}$, $\Delta_3 \equiv 0$ at $n \in \{4, 5\}$, and non-negative self-skewness (Theorem `thm:zn-third-moment`).
4. Non-obtuse star-tree and obtuse orthocentric-simplex ($w = (-1, 3, 3, 3)$ at $n = 4$) null-cone witnesses, exact private diagonal noise invariance, and pairwise externally tangent sphere refutation witnesses for $n \in \{4, 5, 6, 8\}$ (including $r = (1, 2, 3, 4)$ at $n = 4$) (Theorem `thm:null-cone-descartes`).
5. Quantitative instability near the orthocentric cone at $n = 5$ across $t \in \{-1, -0.5, 0, 0.5, 1\}$ (Theorem `thm:instability-B2`).
6. Dual antipodal $(-1)$ catastrophes for $n \in \{4, 5, 6, 8, 10\}$: exact $1$-dimensional rational metric formula, tie-free identical strict distance ordering with $\widehat{\mathrm{CKA}}_1 = -1$, and tie-free Schoenberg-snowflake power transforms (Theorem `thm:dual-catastrophes`).
7. Spherical monotone positivity barrier across random centered-spherical clouds for $n \in \{4, 5, 6, 8\}$ and general-$n$ ($n \in \{4, 5, 6, 8, 10\}$) tie-free negative $\mathrm{CKA}_{\mathrm{cal}}$ witnesses matching the exact rational limit (Theorem `thm:spherical-barrier`).

## Replay

Fast certificate check (under 1 second):

```sh
python3 -B verify_sn_cka.py --check verify_sn_cka.txt
```

Full replay regenerating the certificate JSON:

```sh
uv run -q --no-project --with numpy python3 -B verify_sn_cka.py --seed 2026
```

## SHA-256

- `verify_sn_cka.py`: `7fa37c38132372a46407904ab57d097738ee238aa483adc98345d14219a38974`
- `verify_sn_cka.txt`: `475a0866975a34f8111e0157e4b82162e1e8a3ee982455c81c2b7e4e4a7d34c0`

## Trust boundary

All theorems and lemmas in the chapter have self-contained mathematical proofs (importing only the explicitly cited literature). The script checks the explicit witnesses, exhaustive $S_n$-permutation moments for $n \le 7$, injective graph sums, and closed-form identities in IEEE-754 double-precision arithmetic using NumPy. No machine-checked formalization (Lean) is included.

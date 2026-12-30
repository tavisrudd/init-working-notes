# Verification for Exact B-PEP Comb Records, Prefix-Sharing Deterministic-Horizon Schedules, and the Continuum-Spine Obstruction

`verify_rso5.py` is a zero-float, pure-stdlib Python verifier (`fractions.Fraction` and integer arithmetic only; `parse_float` explicitly disabled) that checks all seven exact rational B-PEP certificates stored in `certs_rso5.json` together with an exact rational $\mathbb{Q}^2$ trajectory cross-check for the simultaneous gradient-norm transfer inequality.

It verifies:

1. Exact topological validity ($p_c < c$), strictly positive rational masses, connectors, and leaf probabilities summing to $1$, and exact root-to-leaf path mass $1$ (condition (T1)) for all seven certificates:
   - `comb-6block-13002` ($D=2$, $6$ nodes, $3$ leaves, $p = 6501/5000 = 1.3002$, $7$ squares, $M_{\mathrm{base}} = 19$, $K = 103/50$);
   - `comb-8block-1304` ($D=3$, $8$ nodes, $4$ leaves, $p = 163/125 = 1.304$, $10$ squares, $M_{\mathrm{base}} = 28$, $K = 56/25$);
   - `comb-12block-1308` ($D=5$, $12$ nodes, $6$ leaves, $p = 327/250 = 1.308$, $16$ squares, $M_{\mathrm{base}} = 42$, $K = 123/50$);
   - `comb-14block-13085` ($D=6$, $14$ nodes, $7$ leaves, $p = 2617/2000 = 1.3085$, $19$ squares, $M_{\mathrm{base}} = 58$, $K = 66/25$);
   - `comb-14block-13088` ($D=6$, $14$ nodes, $7$ leaves, $p = 818/625 = 1.3088$, $19$ squares, $M_{\mathrm{base}} = 58$, $K = 53/20$);
   - `det-comb-9node-1284` ($9$ nodes, $3$ leaves, $p = 321/250 = 1.284$, $13$ squares, $M_{\mathrm{base}} = 27$, $K = 107/50$, strictly deterministic $N(\sigma) \equiv N(M)$);
   - `det-comb-9node-1285` ($9$ nodes, $3$ leaves, $p = 257/200 = 1.285$, $13$ squares, $M_{\mathrm{base}} = 25$, $K = 211/100$, strictly deterministic $N(\sigma) \equiv N(M)$).
2. Exact integer-power contraction bounds $q_b^{p_{\mathrm{num}}} \ge m_b^{p_{\mathrm{den}}}$ and strict contraction $\sum_b \mathrm{node\_prob}(b)\,q_b < 1$ (condition (T2)), plus exact admissibility of $M_{\mathrm{base}} = \lceil 1/\min_b m_b\rceil$ and $K$ over all integers $1 \le k < M_{\mathrm{base}}$.
3. Exact block-mass multiset invariance across all three root-to-leaf paths of `det-comb-9node-1284` ($\{2427/10000, 47/1250, 203/2000, 659/2000\}$) and `det-comb-9node-1285` ($\{1211/5000, 401/10000, 257/2500, 3241/10000\}$) (Theorem `thm:det-horizon-1284`).
4. Exact nonnegativity of multipliers $\mu_k \ge 0$, exact potential cancellation (C1), exact leaf-gradient decoupling (C2), exact linear-function nullspace $S_K u_k = 0$, and exact rational $LDL^\top$ factorization $S_{\mathrm{sub}} = L D L^\top$ with strictly positive pivots $D_r > 0$ (C3) (Theorems `thm:comb-records` and `thm:det-horizon-1284`, Corollary `cor:sc-restart-record`).
5. An independent raw-definition exact rational check in $\mathbb{Q}^2$ of $I_{\mathrm{block}} \ge 0$ and $C(\sigma; x_{\mathrm{in}}) + M^2 G_e \le 2M(f_0 - f^\star)$ (Theorem `thm:bpep-grad-transfer`).

## Replay

Run from this directory (pure Python stdlib, under 1 second):

```sh
python3 -B verify_rso5.py --check
```

## SHA-256

- `verify_rso5.py`: `59c301a2c54d3b9ba1956c12e0a753256bee90ef75be69901557beb9a2c23568`
- `certs_rso5.json`: `b13617f6a19dd40f4a73a0cba0bd35f441cc860722493b27c5f32a9bd7a1c7ff`
- `verify_rso5.txt`: `b689aebafa87e3829081b148204522016e18fe19b1bb2fdab4b98b2bb64ab69d`

## Trust boundary

Theorems `thm:bpep-grad-transfer` and `thm:continuum-comb-obstruction` have self-contained mathematical proofs (importing Lemma 2.1 and Theorem 3.3 of Aitian Zhang, DOI `10.5281/zenodo.25663577`). Theorems `thm:comb-records` and `thm:det-horizon-1284` and Corollary `cor:sc-restart-record` combine those results (and Corollary 4.3 of Zhang) with the seven exact rational certificates in `certs_rso5.json`, checked without floating-point arithmetic by `verify_rso5.py`. No machine-checked formalization (Lean) is included.

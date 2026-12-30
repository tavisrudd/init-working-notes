# Verification for Unequal-Weight Randomized s-Composition, Pell-Lucas Gradient Descent, and I.I.D. Yao Lower Bounds

`verify_rso2.py` certifies the exact rational inequalities for Theorems `thm:pell-lucas-schedule` and `thm:narayana-schedule`, verifies exact Jacobi Gram-matrix inversion for Lemma `lem:jacobi-riesz`, and performs analytic and numerical cross-checks for the remaining statements in the chapter.

It verifies:

1. Exact rational arithmetic (`fractions.Fraction`) for all inequalities in \eqref{eq:unequal-conds} at the Pell--Lucas parameters ($(w_1, w_2, w_3) = (1, 125/387, 1)$, $\rho = 387/125$, $a_1 = 83/1000$, $b_2 = 21/100$, $p = 61/200$), base-case $s$-composability of $r^{(1)}$, Pell--Lucas horizon identity $N_m = L_m - 1$, $\beta_{\mathrm{Pell}} = 1.28221559\ldots > 32/25$, $C_{\mathrm{Pell}} < 1.322$, and the Grimmer--Shu--Wang baseline ($q = 118/29$) (Theorems `thm:unequal-3way` and `thm:pell-lucas-schedule`, Proposition `prop:kway-quadratic-bound`).
2. Exact rational arithmetic (`fractions.Fraction`) for all inequalities in \eqref{eq:unequal-conds} at the asymmetric supergolden Narayana parameters ($(w_1, w_2, w_3) = (1, \rho^{-2}, \rho^{-1})$, $\rho = 16333/10000$, $a_1 = 6543/100000$, $b_2 = 19425/100000$, $p = 2121/10000$), all four deterministic base cases $r^{(0)}, \dots, r^{(3)}$, the Narayana horizon bound $G_m \le (3/\psi)\psi^m$, $\beta_{\mathrm{Nar}} = 1.28347629\ldots > \beta_{\mathrm{Pell}} > 32/25$, and $C_{\mathrm{Nar}} < 1.254$ (Theorem `thm:narayana-schedule`).
3. Derivative, concavity, and root checks for $\Psi(y)$ on $(0, 1/S]$ (Theorem `thm:k2-impossibility`).
4. Exact rational Gram-matrix inversion for $G_{ij} = 2/(i+j+2)$ confirming $\gamma_B^2 = B^2(B+1)^2(B+2)^2(B+3)^2/32$ for $B = 1, \dots, 6$ (Lemma `lem:jacobi-riesz`), plus deterministic seeded Monte Carlo checks (seed `2026`) for Theorem `thm:iid-yao-lower-bound`, Corollary `cor:iid-grad-yao`, and Theorem `thm:block-iid-yao` ($B = 2$).
5. Optional exact PEP SDP check for $k=2$ harmonic $s$-composability when run without `--check` (using `numpy` and `cvxpy`).

## Replay

Fast exact rational and analytic certificate check (pure Python stdlib, under 1 second):

```sh
python3 -B verify_rso2.py --check
```

Full replay including the optional $k=2$ harmonic PEP SDP:

```sh
uv run -q --no-project --with numpy --with scipy --with cvxpy python3 -B verify_rso2.py
```

## SHA-256

- `verify_rso2.py`: `b232fd72a00aa3b5118f91b03d85f7dec76dde599dd81cd2ddea6a0032dcfd7a`
- `verify_rso2.txt`: `51ebf40414e872a7092de2b8b6661884eb997933dcbcc0f49680fe3aa16d423d`

## Trust boundary

All theorems, propositions, lemmas, and corollaries in the chapter have self-contained mathematical proofs (importing only Theorem 4.1, Lemma 4.2, and Corollary 4.3 of Grimmer, Shu, and Wang, `arXiv:2612.42935v1`). In Theorems `thm:pell-lucas-schedule` and `thm:narayana-schedule`, all base-case and seven-inequality conditions in \eqref{eq:unequal-conds} are certified in exact rational arithmetic via Python's `fractions.Fraction`. No machine-checked formalization (Lean) is included.

# Verification for Unequal-Weight Randomized s-Composition, Pell-Lucas Gradient Descent, and I.I.D. Yao Lower Bounds

`verify_rso2.py` certifies the exact rational inequalities for Theorem `thm:pell-lucas-schedule` and performs analytic and numerical cross-checks for the remaining statements in the chapter.

It verifies:

1. Exact rational arithmetic (`fractions.Fraction`) for all inequalities in \eqref{eq:unequal-conds} at $(w_1, w_2, w_3) = (1, 125/387, 1)$, $\rho = 387/125$, $a_1 = 83/1000$, $b_2 = 21/100$, $p = 61/200$, base-case $s$-composability of $r^{(1)} = [1, 1 + 12/125]$, Pell--Lucas horizon identity $N_m = L_m - 1$, exponent $\beta_{\mathrm{Pell}} = \log(387/125)/\log(1+\sqrt{2}) = 1.28221559\ldots > 32/25 = 1.280$, and leading constant $C_{\mathrm{Pell}} < 1.322$ (Theorem `thm:pell-lucas-schedule`).
2. Exact rational cross-check of the Grimmer--Shu--Wang equal-weight baseline ($q = 118/29$) under Theorem `thm:unequal-3way` and the quadratic moment bound $\mathbb{E}[A^2 B^2] \le (w_1 w_2 w_3 / q)^2$ (Proposition `prop:kway-quadratic-bound`).
3. Derivative, concavity, and root checks for $\Psi(y)$ on $(0, 1/S]$ (Theorem `thm:k2-impossibility`).
4. Deterministic seeded Monte Carlo checks (seed `2026`) of the $\frac{7}{256N}$ lower bound across five i.i.d. stepsize laws including signed Gaussian stepsizes (Theorem `thm:iid-yao-lower-bound`).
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

- `verify_rso2.py`: `a7bbb972451ceb245ca751b027e6c232c03e3bb9c88891416ad541cdda737144`
- `verify_rso2.txt`: `3886afde127213003abd37d6f1750f911e0ec67447da12a23eeabb0280062bf5`

## Trust boundary

All theorems, propositions, and lemmas in the chapter have self-contained mathematical proofs (importing only Lemma 4.2, Corollary 4.3, and Theorem 4.1 of Grimmer, Shu, and Wang, `arXiv:2612.42935v1`). In Theorem `thm:pell-lucas-schedule`, the seven inequalities in \eqref{eq:unequal-conds} (all strict for the Pell--Lucas parameters) are certified in exact rational arithmetic via Python's `fractions.Fraction`. No machine-checked formalization (Lean) is included.

# Verification

This folder contains the verification script, exact rational dual certificates, and expected output for *Randomization Phase Transition for Bounded-Variance SGD and PEP Resistance Hierarchy*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso3_rso4.py --check --seed 20261229 --trials 400 > verify_rso3_rso4.txt
```

## Fast Check

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso3_rso4.py --check --seed 20261229 --trials 400
```

Expected final line: `ALL CHECKS PASSED.`

The script checks representative numerical instances of the pathwise high-noise bound (`thm:pathwise-resistance`) and the universal $c$-cap Riccati boundary law (`thm:threshold-law`), verifies symbolically over $\mathbb{Q}(\sqrt{3})$ the rank-$1$ dual factorization at $h^{\mathrm{pl}} = (\sqrt{3}, 3/2)$ (`prop:n2-plateau-exact`), certifies the exact rational $9 \times 9$ $LDL^\top$ dual matrices from `n2_rational_cert.json` (`thm:n2-phase-transition`) and `n2_push_cert.json` (`thm:n2-push`) together with the exact symbolic deterministic lower bounds, verifies the exact rational constants in the noisy $3$-way composition and variance-budget splitting (`lem:noisy-3way`, `lem:bounded-var-rand-blocks`) and the log-free PD-join recurrence including the $M = \lfloor N/8 \rfloor, K = 2$ edge case (`thm:asymptotic-phase-transition-nolog`), and checks the Chebyshev $T_5$ minimax value $1/50$ and the $d \ge 2$ Game 2 counterexample (`thm:pep-hierarchy`, `rem:game2-dim`).

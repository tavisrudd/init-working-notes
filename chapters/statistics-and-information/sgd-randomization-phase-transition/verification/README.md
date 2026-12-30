# Verification

This folder contains the verification script, exact rational dual certificate, and expected output for *Randomization Phase Transition for Bounded-Variance SGD and PEP Resistance Hierarchy*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso3_rso4.py --check --seed 20261229 --trials 400 > verify_rso3_rso4.txt
```

## Fast Check

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso3_rso4.py --check --seed 20261229 --trials 400
```

Expected final line: `ALL CHECKS PASSED.`

The script checks representative numerical instances of the pathwise high-noise bound (`thm:pathwise-resistance`) and the universal $c$-cap Riccati boundary law (`thm:threshold-law`), verifies symbolically over $\mathbb{Q}(\sqrt{3})$ the rank-$1$ dual factorization at $h^{\mathrm{pl}} = (\sqrt{3}, 3/2)$ (`prop:n2-plateau-exact`), certifies the exact rational $9 \times 9$ $LDL^\top$ dual matrix from `n2_rational_cert.json` (`thm:n2-phase-transition`), verifies the exact rational constants in the noisy $3$-way composition and variance-budget splitting (`lem:noisy-3way`, `lem:bounded-var-rand-blocks`), and checks the Chebyshev $T_5$ minimax value $1/50$ (`thm:pep-hierarchy`).

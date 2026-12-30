# Verification

This folder contains the verification script and expected output for *Exact Randomized Minimax Stepsize Laws for Smooth Convex Optimization*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso1.py --check > verify_rso1.txt
```

## Fast Check

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso1.py --check
```

Expected final line: `ALL CHECKS PASSED.`

All $N = 1$ results in the chapter are proved analytically in the text; the script checks representative numerical instances of the $N = 1$ primal--dual identities, symbolically verifies the $(\theta, q)$ algebraic reductions (`thm:strong-mixed-minimax`, `cor:strong-game3`, `cor:strong-mixed-kappa2`) in SymPy, and certifies the $N = 2$ Lemniscate bound (`thm:n2-lemniscate`) in exact `fractions.Fraction` rational arithmetic via $5 \times 5$ $LDL^\top$ factorization.

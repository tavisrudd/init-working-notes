# Verification

This folder contains the verification script and recorded output for *Critical-Line Bounded-Variance SGD, Capped-HH Resistance, and Unequal-Weight 3-Way Acceleration*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso6.py --check --seed 20261230 > verify_rso6.txt
```

## Fast Check

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso6.py --check --seed 20261230
```

Expected final line: `ALL RSO6 CHECKS PASSED.`

## SHA-256 Checksums

- `verify_rso6.py`: `50a80b4b5e8c499dbbe5115460c57e7cf4283a601702389a589192d0b7d17f05`
- `verify_rso6.txt`: `ed78c2a194276c6bb7973a701773fd47aa46232e3581589b62336badd12d3702`

## Coverage

The script verifies in exact rational arithmetic all seven composition inequalities, positive definiteness $\det M_2 > 0$, the sharp H\"older tail-peeling criterion $\mathcal{H}_{1-1/\beta}(W, \pi) < 1$, and explicit rational splitting vectors with $\gamma = 1/4 > 1 - 1/\beta$ ($\delta_{1/4} < 1$) for equal-weight GSW, Pell--Lucas, and Narayana (`lem:noisy-unequal-3way`, `thm:weighted-splitting`, `cor:pell-narayana-sgd`); checks the critical-line $\alpha = 1/2$ exponent separations $\Delta_\beta > 0$ and strict exponent ordering across $\alpha > 1/2$ (`thm:critical-line`); and verifies symbolically over $\mathbb{Q}(\sqrt{3})$ the exact $N = 2$ plateau exit $\sigma^2_{\mathrm{exit}}(2) = (88\sqrt{3} - 126)/1839$, the Case~A factorization $(h_1 - 3/2)^2 q_A(h_1)$, the Case~B exact sum-of-squares decomposition of $p_{137}(h_1)$ with $\alpha = 81/10$, the Case~C unconstrained quadratic minimum over all signed $h_0 \in \mathbb{R}$ for $h_1 \ge 6$ (`thm:n2-plateau-resistance`), and representative $1$-capped HH pathwise instances for $N \in \{2, 3, 4, 5, 10\}$ (`thm:1cap-resistance`).

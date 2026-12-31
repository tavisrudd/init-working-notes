# Certified explicit-formula bounds for odd symmetric powers

This directory contains the reproducible interval-arithmetic verification for Theorem `thm:analytic-rank-bounds` of "Hyperoctahedral Projectors, Wild 2-Adic Conductors, and Symmetric-Power Analytic Ranks".

## Files

- `certify_sym_explicit_formula.py` — computes exact integer point counts $a_p(E) = p + 1 - \#E(\mathbb{F}_p)$ for all primes $p \le \lceil e^L \rceil + 10$ and evaluates the Weil–Mestre explicit-formula upper bound in 40-digit interval arithmetic (`mpmath.iv`) using the Odlyzko–Poitou/Mestre kernel $f_L(x) = (1 - |x|/L)\cos(\pi|x|/L) + \pi^{-1}\sin(\pi|x|/L)$ on $[-L, L]$.
- `explicit_formula_cert.json` — saved certificate recording the minimal models, exact curve invariants, conductors, support radii $L$, prime cutoffs, and rigorous interval enclosures for all seven `(curve, Sym^n)` cases (`39a4`, `312`, `2793`, `105`, `37a1` $\mathrm{Sym}^3$ and $\mathrm{Sym}^5$, and `176c2` $\mathrm{Sym}^5$).
- `sym3_explicit_formula.txt` — exact expected standard output of a full replay.
- `SHA256SUMS` — SHA-256 digests of the three files above.

## Replay

From this directory, run:

```sh
sha256sum -c SHA256SUMS
uv run --offline --with mpmath --with numpy python3 certify_sym_explicit_formula.py --check explicit_formula_cert.json
uv run --offline --with mpmath --with numpy python3 certify_sym_explicit_formula.py | cmp - sym3_explicit_formula.txt
```

The first command verifies file integrity. The second command re-checks the minimal certifying support radius $L$ for every curve in under 3 seconds and prints `ALL CERTIFICATE CHECKS PASSED.`. The third command performs a full replay across all recorded support radii $L \le 9.0$ ($p \le 8103$) in under 5 seconds and succeeds silently when the output matches `sym3_explicit_formula.txt` byte for byte.

## Trust boundary

The script certifies the numerical upper bounds on the right-hand side of the explicit formula given the minimal models, local reduction types, and conductors proved in the chapter. The analytic continuation, functional equation, order bound, and Generalized Riemann Hypothesis for $L(\mathrm{Sym}^{2k-1} E, s)$ are imported from the pinned external Lean 4 development `constantterm/gln` at commit `2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474`.

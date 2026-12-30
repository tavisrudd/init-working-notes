# Verification

This folder contains the numerical and symbolic verification script and expected output for *Chow-Rashevskii Collapse of Nonlinear Partial Views and Step-2 Carnot HGR Spectra*.

## Replay

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_chow_rashevskii.py --check > verify_chow_rashevskii.txt
```

## Fast Check

```sh
uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_chow_rashevskii.py --check
```

Expected final line: `ALL 6 CHECKS PASSED.`

All mathematical results in the chapter are proved analytically in the text; the script provides independent double-precision quadrature checks of the spectral formulas and symbolic SymPy Lie-bracket rank checks.

# Verification

This folder contains the numerical verification script and expected certificate output for *Procrustes Holonomy, Orientability Thresholds, and Bures-Wasserstein Curvature*.

## Replay

```sh
uv run -q --with numpy --with scipy python3 verify_procrustes_holonomy.py --seed 20261229 > verify_procrustes_holonomy.txt
```

## Fast Check

```sh
uv run -q --with numpy --with scipy python3 verify_procrustes_holonomy.py --check verify_procrustes_holonomy.txt
```

Expected output: `CHECK PASSED`.

All mathematical results in the chapter are proved analytically in the text; the script provides independent double-precision floating-point checks of representative instances and equality cases.

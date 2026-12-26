# Verification of near-torsion sensitivity, dual-slack, and conditioning identities

`verify_near_torsion_sensitivity.py` uses only the Python 3 standard library (`decimal` at precision 80, `fractions`, `io`, `math`, `os`, `sys`), runs single-threaded with zero randomness, and reproduces `verify_near_torsion_sensitivity.txt` byte-for-byte in roughly 4.8 seconds and under 50 MB of memory.

## What each suite certifies

- **Suite 1 (`[-1, 0] U [1, 2]`, `N = 2` and large-`N` limit):** Exact vertex weights, total-variation jump `2/3`, exact first-order vertex selection and dual-slack slopes against 80-digit Newton solves at `eps = 1e-7`, 80-digit central-difference check (`h = 1e-24`, 6-panel by 80-node Gauss--Legendre quadrature with sine endpoint desingularization) of the Riemann-bilinear Jacobian (`max err = 2.343e-50`), and the large-`N` jump limit (`N = 2, 4, 6, 8, 10, 12`) approaching `(G/pi) int_{B_1} |D_0|^{-1/2} dx = 0.5365910036`.
- **Suite 2 (`[0, 1] U [4, 9]`, `N = 3`):** Exact vertex weights, jump `33/56`, asymmetric slack slopes `8` and `10`, exact rational proportionality `\nabla F_3 / \Lambda_v(1) = +1/72`, Jacobian error `1.213e-50`, Poncelet rotation cross-check (`|\omega_1 - \rho| = 7.35e-55`), and the exact second-order expansion for the quadratic tangency `E(\varepsilon) = [0, 1+\varepsilon] U [4, 9+3\varepsilon]` (`\mu_1 = 24, c_1 = 2, \mu_2 = 9`, slack coefficient `4` on `S_{(0)}` versus `\mu_2 = 15/2`, infeasible coefficient `-5` on `S_{(1)}`), confirmed at `\varepsilon = \pm 1e-6`.
- **Suite 3 (`[1, 4] U [9, 36]`, `N = 4`):** Exact jump `25/63`, asymmetric slopes `765` and `935`, exact proportionality `\nabla F_4 / \Lambda_v(1) = +1/2160000`, and Jacobian error `3.532e-52`.
- **Suite 4 (`[-3, -2] U [-1, 1] U [2, 3]`, `N = 3`):** Exact vertex weights and Vieta kite coordinates `(-2, 1), (-1, 0), (-2, -1), (-4, 0)`, enumeration of all 4 unordered two-sided jump pairs across the 360-degree circle, verification that both extreme rays of `-K_{(1,0)}` lie strictly inside `\mathrm{int} K_{(0,1)}`, all four open chambers at `\varepsilon = 1e-6`, adjacent jump `(0,0) <-> (0,1)`, `0-2-1` dimension transition along `v = (0,0,0,0,-1,0)`, linear codimension-1 ray `v = (0,0,1,0,0,1)` (`sl(-1+\varepsilon)/\varepsilon^2 \approx 2`, `sl(1)/\varepsilon \approx 8`), exact rational and gap-extrema monotonicity check for the curved 1D-edge family `E(\varepsilon) = [-3,-2] U [-1+\varepsilon,1] U [2, 3 + 2\varepsilon/(2-\varepsilon)]` (edge `[-2, -1+\varepsilon] x {t(\varepsilon)}`) at `\varepsilon \in {0.01, 0.1, 0.3, 0.43}`, Jacobian error `1.419e-50`, exact wall-ray angles `[-171.60, -11.05, -78.95, +81.60]` degrees, and first-quadrant split across `K_{(1,1)}` and `K_{(0,1)}`.
- **Suite 5 (`[-5, -4] U [-3, 3] U [4, 5]`, `N = 4` and asymmetric `\ell = 3, N = 3`):** All four open chambers at `\varepsilon = 1e-6`, Jacobian error `1.003e-50`, and Jacobian verification (`1.120e-49`) for the asymmetric cubic `T_0(x) = x^3 - 10x + 2, M_0 = 5`.
- **Suite 6 (`k^2` magnification):** Checks `\ell = 2, m = 2, k \in {2, 3}` (`3.99980002`, `8.99880016`) and `\ell = 3, m = 3, k = 2, \sigma^* = (1,0)` with zero active points on the middle band (`3.99986666`).
- **Suite 7 (conditioning, regimes, and continuous TV):** Exact mixture sandwich at `\varepsilon = 1e-4`, transverse `\chi^2` curvature ratio `0.99999236`, regime (ii)/(iii) dropped-endpoint mass points at `\varepsilon = 1e-8` (`w_0 = 0.54` at `\delta = 1e-2`, `w_0 = 0.97` at `\delta = 10`), `\ell = 3` peak vertex weight `W_1^* = 2/5 > w_{-2}^{(1,0)} = 3/10`, `\ell = 3` two-vertex `C_{\mathrm{TV}}` pair (`obs/pred = 0.999003`), and the three-atom continuous `TV = 1` witness on `[-1, 1]` matching the analytic coefficient `4c + (5/2)(c')^2 = 0.55625`.
- **Suite 8 (`D`-optimal contrast):** Exact `\mathbb{Q}(\sqrt{73})` arithmetic certifying Kiefer--Wolfowitz optimality (`d_0(x_a) = 0`), `(M_*^{-1})_{2,2} = (-23 + 5\sqrt{73})/18 > 0`, and the exact implicit-function derivative `dw_D / de_4` against 80-digit Newton solves at `\varepsilon = \pm 1e-6` (`max err = 2.188e-7`); and 80-digit symmetric `D`-optimal solution on `[-3,-2] U [-1,1] U [2,3]` (`N = 3`) with `(M_*^{-1})_{3,3} = 0.032808 > 0` and left/right derivative agreement `7.596e-7`.

## Scope limits

Exact arithmetic certifies the polynomial identities, vertex weights, gradients, Vieta kite coordinates, second-order tangency expansion, curved edge identities, and `\mathbb{Q}(\sqrt{73})` `D`-optimal data. All Newton solves, central differences, and Gauss--Legendre quadratures are high-precision numerical cross-checks (band feasibility in the perturbed Chebyshev solver is checked on a 40-subinterval grid per band). The general theorems are proved analytically in the text. No formal kernel-checked proof is included.

## Replay commands

Run from this directory (`verification/`):

    python3 -B verify_near_torsion_sensitivity.py > verify_near_torsion_sensitivity.txt
    python3 -B verify_near_torsion_sensitivity.py --check

The `--check` command must exit `0` and print `EXACT MATCH`.

## SHA-256 checksums

- `verify_near_torsion_sensitivity.py`: `729ea883c299a3aa1acc58d2ed40c2e8783e6fc7b19e4248a8476cbe8c59cf65`
- `verify_near_torsion_sensitivity.txt`: `6a9e4abbd7f7d8fa3ee05c1f2fd4c3372c7fedaa2cdfe52f37f666aeb3e8866a`

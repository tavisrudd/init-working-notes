# Positive circle quadrature after node loss

Can the retained nodes integrate every trigonometric polynomial through
degree k with positive weights? A surviving gap strictly longer than
1/(k+1) rules this out by the [sign test](https://github.com/tavisrudd/random-circle-quadrature).
The largest gap exposed by h erasures is the largest sum of h+1
consecutive spacings. The solver deletes the h interior nodes of a
maximizing arc. Only the negative result witnesses failure of robustness
against arbitrary erasures. Finding weights after that attack answers
one specific deletion pattern.

## Native decisions versus a blind linear program

For 384 fixed cases the integer gap test rejected 186. The iterative
solver returned 141 positive weight sets. All 327 decisions agreed
with a numerical LP. Of the other 57, the LP found 54 feasible.
A small enough gap alone never counts as success.

| Degree | Losses | Nodes | Native ms for 32 | Rejected | Weights | Unresolved | LP ms for 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4 | 129 | 0.022 | 32 | 0 | 0 | 240 |
| 16 | 4 | 343 | 1.70 | 0 | 31 | 1 | 428 |
| 32 | 5 | 322 | 0.064 | 32 | 0 | 0 | 1188 |
| 32 | 5 | 858 | 7.09 | 0 | 31 | 1 | 2320 |
| 64 | 8 | 919 | 0.222 | 32 | 0 | 0 | 9871 |
| 64 | 8 | 2450 | 39.37 | 0 | 31 | 1 | 15090 |

The native clock includes copying precomputed points, sorting,
erasure search and any weight solve. It reuses scratch. A returned
weight vector has positive finite entries and maximum absolute residual
below 1e-10. Python independently checks all such vectors with direct
trigonometric calls to 2e-10. These are numerical witnesses. There is
no interval proof for a positive floating-point solution.

The LP clock begins with the retained nodes. It includes construction,
conversion and a SciPy HiGHS interior point solve minimizing the largest
absolute Fourier residual with nonnegative weights of unit sum. A
solver error triggers dual simplex and both times are counted. One
case needed the retry. The LP uses 1e-8 as numerical acceptance
threshold. Its column sums individual timings from one pass, unlike
the repeated native median. It solves a more general optimization
problem and is the fallback. For 2450 nodes the single unresolved
case alone cost another 529 ms by LP.

## Scaling and replay

For a finite reference size solve x−h+h log(h/x)=log k with x>h,
using x=log k at zero losses. Multiply kx by the displayed percentage
and round up. This reference scale is not an exact finite threshold.
The sweep draws 1024 seeded sets of 52-bit turns per size and loss
budget. At degree 256 and 16 erasures, a fatal gap occurred in 1024,
878 and 0 sets at 6384, 8512 and 12767 points respectively. Weight
attempts cover only unscreened cases among the first 32 seeds through
degree 64 and four seeds above. The solver corrects Voronoi weights by
conjugate gradients with up to eight reweightings and 80 steps each.
An unsuccessful correction returns unresolved.

Run the parent replay for the native study. From this directory use
Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3 for the paired control.

```sh
sha256sum -c control.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 2 python3 -B control.py
```

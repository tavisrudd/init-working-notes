# Computational verification

All eight numbered statements in this chapter are proved in the text without computer assistance. The script `verify_jepa_cohomology.py` certifies the non-uniform $3$-cube numerical separation $K_2 \approx 2.0758 < K_\infty \in [3.54799, 3.54823] < \sqrt{3}\,K_2 \approx 3.5953$ in Remark `rem:tv-and-asymmetry` (via a primal vector witness $\varphi$ and a simplex-dual weight vector $\alpha \in \Delta_2$ with $\alpha \ge 0$, $\sum_j \alpha_j = 1$) and numerically checks the main inequalities, positive-definite $\pi$-reversible witnesses, binary-channel criterion, and punctured $k$-cube spectra ($k=2,\dots,12$) on concrete instances.

## Replay

Fast certificate check (seconds, requires `numpy`):

```sh
uv run --with numpy python verify_jepa_cohomology.py --check verify_jepa_cohomology.txt
```

Expected last line:

```text
ALL CERTIFICATES VERIFIED OK
```

Full regeneration from fixed seed `20261229` (requires `numpy` and `scipy`):

```sh
uv run --with numpy --with scipy python verify_jepa_cohomology.py > verify_jepa_cohomology.txt
```

## File SHA-256 digests

- `verify_jepa_cohomology.py`: `9eb6130e2538d3ac999b9803bc769dfd24587e5623ef9edda96cd9205806d7f7`
- `verify_jepa_cohomology.txt`: `291b46c23f23fb4280bd32a291285afd9ca523336033a037ca18d7c70f98a8af`

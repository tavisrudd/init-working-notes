# Verification for Conformal Rigidity of Neighbor and Spanning-Tree Alignment

This directory contains numerical cross-checks for the closed forms, stability bounds,
slope ratio, spherical Möbius scaling, two-dimensional anisotropic MST vs. mKNN overlap,
and one-dimensional quadrature for the Möbius CKA phase transition. No proof in the chapter
depends on these computations.

## Files

- `verify_conformal_mknn.py`: self-contained Python verification and certificate-checking script.
- `certificate.json`: recorded numerical certificate produced with `--seed 20261229`.
- `expected_output.txt`: expected output of the certificate check.

## Replay and certificate check

Fast certificate check (< 2 s):

```sh
uv run --with numpy --with scipy python3 verify_conformal_mknn.py --check certificate.json
```

Full regeneration of `certificate.json`:

```sh
uv run --with numpy --with scipy python3 verify_conformal_mknn.py --seed 20261229 --write-cert certificate.json
```

Note: in the finite-sample MST checks (Blocks 4 and 5), the spanning tree is computed on a
sparse $k_{\mathrm{mst}}$-NN graph ($k_{\mathrm{mst}} = 40$ on $S^2$, $35$ on $[0,1]^2$)
whose connectivity is verified (`nnz == n - 1`).

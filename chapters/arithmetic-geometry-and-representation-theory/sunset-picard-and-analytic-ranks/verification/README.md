# Certified explicit-formula bounds for equal-mass sunset K3 and CY3 motives

This directory contains the reproducible trace generator, interval-arithmetic certification script, and Groebner-basis smoothness check for Propositions `prop:tame-conductors` and Theorems `thm:sunset-k3-picard-ranks` and `thm:sunset-cy3-analytic-ranks` of "Odd-Convolution Tate-Pole Bounds, Sunset K3 Picard Ranks, and Five-Edge Calabi–Yau Analytic Ranks".

## Files

- `compute_traces.c` — computes exact alternating-projector Frobenius traces via the Chebyshev–Kloosterman identities (`thm:chebyshev-kloosterman`) for the 4-edge sunset K3 fibres $s \in \{5, 11, -1, 1\}$ ($p \le 3000$) and the 5-edge sunset CY3 fibres $s \in \{5, -7, 17\}$ ($p \le 3000$, plus $\mathbb{F}_{p^2}$ traces for odd $p \le 53$), aborting if any rounded trace deviates from an integer by at least $10^{-3}$.
- `certify_sunset_gln.py` — evaluates the odd-convolution Tate-pole upper bound (`lem:odd-convolution-tate`) and the Mestre analytic-rank bound at $L = 8.0$ in 40-digit interval arithmetic (`mpmath.iv`) with outward-rounded IEEE-754 output, and checks $\mathbb{F}_2$ ($s \equiv 1 \pmod 2$) and $\mathbb{F}_3$ ($s \equiv 2 \pmod 3$) smoothness of the permutohedral K3 model via SymPy Groebner bases.
- `sunset_gln_cert.json` — saved certificate recording the Groebner-basis smoothness witnesses and outward-rounded interval enclosures for all six K3 cases and all three CY3 cases.
- `sunset_gln_cert.txt` — exact expected standard output of a full replay.
- `SHA256SUMS` — SHA-256 digests of the four files above.

## Replay

From this directory, run:

```sh
sha256sum -c SHA256SUMS
uv run --offline --with mpmath python3 certify_sunset_gln.py --check sunset_gln_cert.json
cc -O3 compute_traces.c -lm -o compute_traces && ./compute_traces > traces.json && cp sunset_gln_cert.json orig_cert.json && uv run --offline --with mpmath --with sympy python3 certify_sunset_gln.py --traces traces.json --out sunset_gln_cert.json | cmp - sunset_gln_cert.txt && cmp -s orig_cert.json sunset_gln_cert.json
```

The first command verifies file integrity. The second checks the saved certificate JSON and prints `OK: verified 6 K3 certificates, 3 CY3 certificates, and F2/F3 Groebner smoothness.`. The third recompiles the trace generator, regenerates all traces and 40-digit interval enclosures, and checks that both the standard output and the certificate JSON match byte for byte.

## Trust boundary

The scripts certify the $\mathbb{F}_2/\mathbb{F}_3$ Groebner smoothness and the numerical explicit-formula upper bounds given the trace identities, non-alternating decomposition, and conductor bounds proved in the chapter. The analytic continuation, functional equation, order bound, and Generalized Riemann Hypothesis for the projector motives $M_s$ and $W_s$ are imported from the pinned external Lean 4 development `constantterm/gln` at commit `2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474`.

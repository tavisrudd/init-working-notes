# Filtering a hidden chain after checking its state groups

A state changes before each binary observation. We need the sequence
likelihood and the posterior over groups. Two integer checks suffice for
this model. All states in each group must have equal observation laws
and equal transition masses into every destination group. Summing a
prediction over groups then gives the reduced prediction, and multiplying
by the common observation probability preserves the identity. This does
not recover individual state probabilities. For context see
[the introduction to B17](../../chapters/probability-geometry-and-computation/what-a-nearly-exact-reduction-preserves/introduction.tex).

## Costs including setup

| Representation | States | Steps | Full ms | Reduced ms | Ratio |
|---|---|---:|---:|---:|---:|
| Dense | 24 to 6 | 65536 | 6.17 | 2.28 | 2.7 |
| Dense | 96 to 24 | 16384 | 15.22 | 1.61 | 9.4 |
| Dense | 384 to 96 | 1024 | 10.46 | 1.00 | 10.5 |
| Dense | 1536 to 96 | 64 | 18.80 | 0.301 | 62.5 |
| Sparse | 24 to 6 | 16384 | 1.37 | 0.439 | 3.1 |
| Sparse | 96 to 24 | 16384 | 5.01 | 1.00 | 5.0 |
| Sparse | 384 to 96 | 16384 | 20.40 | 3.56 | 5.7 |
| Sparse | 1536 to 96 | 16384 | 81.75 | 3.80 | 21.5 |

Both cold clocks include conversion from the same dense integer input.
The reduced arm checks the proposed groups and aggregates the initial
distribution. Neither clock includes locating groups, generating data or
sampling observations. Dense updates cost quadratic work in the active
dimension. Sparse updates visit each stored edge and state. Both reuse
two probability buffers and allocate nothing per observation. The dense
build emits AVX-512 fused multiply-add operations on this host.

At 384 dense states one observation took 0.027 ms full and 0.040 ms
reduced. Four took 0.061 and 0.043 ms. At 1536 dense states, preparing
once reduced the 64-step times to 17.89 and 0.064 ms. Independent
NumPy matrix products on the same prepared inputs took 19.74 and
0.160 ms. At 1536 sparse states the prepared Rust times were 81.05
and 3.52 ms against 108.45 and 47.63 ms using SciPy CSR. Python
dispatch, temporary arrays and reductions are included in that control.
Use within-implementation comparisons to isolate the grouping effect.

## Checks and limits

The generator creates exactly aggregable groups by construction. The
sparse version connects neighboring groups on a ring. All observations
have positive probability. These synthetic models say nothing about
how often a real dataset admits such a reduction. The gate works on
integer weights. Normalized filtering uses double precision.

The tests check all 24 point starts and all 256 eight-bit words for the
small dense model, compare dense and sparse implementations and require
rejection of single-unit defects. At every step of eight longer traces
the maximum posterior total variation was below 6.4e-15. Forcing the
old six-group filter on the perturbed dense 24-state model produced
maximum TV 0.0211 after a transition change and 0.0739 after an emission
change. Both failed the gate. Approximate filtering needs separate bounds.

Use the parent replay, then from this directory verify the independent
control with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. It rebuilds the
matrices and checks the native log likelihoods before timing.

```sh
sha256sum -c control.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 2 python3 -B control.py
```

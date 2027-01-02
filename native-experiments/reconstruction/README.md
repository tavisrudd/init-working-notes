# Reconstructing erased Bernoulli outcomes

All outcomes are missing and the common bias can be anywhere in [0,1].
Choose one distribution on the count that minimizes worst-case total
variation. Sample positions uniformly given the count. The
[ordered reconstruction paper](https://github.com/tavisrudd/ordered-reconstruction)
gives the partition formula and the entry rule used here. A single
plug-in bias has worst-case error at least 1−2^-m from the two endpoints.
Bias one half achieves that bound. Large errors remain even with the
optimal reconstruction.

| Trials | Blocks | Numerical optimum | Checked interval, rounded out | Solve and check, ms |
|---:|---:|---:|---:|---:|
| 3 | 3 | 0.583333 | [0.583333, 0.583425] | — |
| 32 | 5 | 0.789099 | [0.789099, 0.789336] | 0.124 |
| 128 | 9 | 0.871281 | [0.871280, 0.871524] | 1.103 |
| 512 | 15 | 0.924966 | [0.924966, 0.925211] | 11.783 |
| 1024 | 20 | 0.943487 | [0.943487, 0.943732] | 40.297 |

## Cost and controls

The search uses monotone optimal cuts and stops when the ratio ceases
to increase. A numerical prefix envelope gives a law. Reflection and
averaging remove any preference for a sign. At three trials that gives
(5,1,1,5)/12 before dyadic rounding. The comparison exhausts candidate
cuts at each layer with the same stopping rule. At 1024 trials the
searches took 14.30 and 144.20 ms. The faster search uses order
N log N block requests per layer for N counts. The baseline uses order
N squared. Individual block evaluations have variable cost. Both cache
a triangular table and allocate scratch during the measured solve.
The prepared search stores predecessors in 16 bits and returns a
borrowed partition. The caller can reserve a fixed layer budget. A
short buffer returns no solution. The timed wrapper starts with up to
24 rows and retries with more space if needed. At 1024 trials the
prepared version needs 65,872 bytes of scratch in addition to the
4,214,800 bytes requested for the block table and log coefficients.
The integer checker has separate storage.
This prototype does not implement the paper's near-linear bit algorithm.

At 128 trials a separate finite-grid SciPy/HiGHS LP gave 0.871128
on 129 settings in 62.12 ms median over three solves. Matrix assembly
and numerical solution are included. Imports and a small warm-up are
excluded. A finite-grid LP solves a different, relaxed problem. Its
estimate alone cannot certify the entire interval.

## What the integer checker establishes

The stored law and bounds use units of 2^-52. At a rational setting
compute relative probabilities from a mode with unit weight. The
outward ratios are at most one. Round products down and up, then divide
lower weights by the upper total, rounding down. This gives a lower
bound on each binomial probability. For each partition block evaluate
that bound at its stored setting. Sum, subtract one and divide by the
number of blocks for a lower bound on the minimax radius. At any grid
setting, subtracting the lower overlap with the supplied law from one
bounds the law's error from above.

Between two grid settings use the linear interpolation error for each
event probability separately, then maximize over events. On an interval
of width w the allowance is w²/8 times a uniform absolute second
derivative bound. The binomial second-difference identity gives
2m(m−1). For an interior interval [a,b], a second bound is
2m/(a(1−b)). Indeed the second derivative of a mass is the mass times
the squared log derivative plus the log's second derivative. The
expectations of the squared score and the negative second log derivative
both equal m/(p(1−p)). Summing absolute bounds over any event suffices.
The checker uses the smaller allowance, rounds up and subdivides as
needed. It checks the final width against 1/4096. At 1024 trials this
used 3269 rows in 23.13 ms versus 32769 rows in 230.41 ms for the
uniform bound. Neither the floating search nor the LP is trusted by
the checker.

## Replay

Use the parent replay for the native comparison, then run the following
commands here. The independent Python check uses arbitrary-size integers
for all block witnesses, all grid rows through 32 trials and a subset
of rows at larger sizes. The optional LP uses Python 3.12, NumPy 2.2.6
and SciPy 1.15.3. Raw observations are in grid.csv.

```sh
python3 -B summary.py
sha256sum -c grid.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 2 python3 -B grid.py
```

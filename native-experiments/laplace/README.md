# Recovering a Laplace surface in measurement batches

The oracle reports a transform rounded to the nearest 1/512. Coordinates
are nonnegative and sum to at most one. A mass of 0.45 at the origin and
five positive rates keep the surface above 0.45. Only the support bound
R = exp(W) is used to schedule probes. The design adapts the
[axis bracketing construction](https://github.com/tavisrudd/adaptive-laplace-recovery)
to a finite grid and a 10% relative surface error goal.

## Paid measurements for the first example

| W | Full grid | Two batches | Three | Four | Binary |
|---:|---:|---:|---:|---:|---:|
| 24 | 2553645 | 7776 | 5567 | 5228 | 5011 in 12 rounds |
| 192 | 152565549 | 29816 | 7834 | 6545 | 5625 in 15 rounds |

These columns use the front-loaded schedule. The full grid is one
specific nonadaptive control. At W=24, materializing it cost 82.42 ms
against 0.533 ms for two batches. At W=192 the full column is an exact
count on the floating mesh without materializing replies. Two, three,
four and binary batches took 3.15, 0.477, 0.347 and 0.258 ms with a
local oracle. External round-trip times can reverse that ordering.
For instance a fourth batch saves 1289 calls over three at W=192.
A fourth redesign costing more than 1289 serial calls removes the saving.

## Design and validation

Put h=1/64 and eta=1/1024. Axis knots cut the integral of
min(R,1/u) into steps of h. Each interval starts with a reply above
a chosen level and ends below. One batch probes all selected dividers
before making the next choice. Previously measured values are cached.
The final batch queries products of remaining points in the simplex.
The answer table uses the lower-left knot. The measured gap is the
largest true marginal drop across consecutive retained axis coordinates.

Plans 2, 3 and 4 use the paper's asymptotic branching prescription
with these experimental mesh constants. It queries the entire grid at
W=24 for two batches. Plans 6, 7 and 8 are finite-size alternatives
with two, three and four batches. For N axis knots and s batches take
b=ceil((N/64)^(1/(s−1))), at least two. Use 64b first divisions and
b thereafter. Plan 0 uses binary subdivisions. The front-loaded rule
spends more probes on the axes early. No asymptotic improvement is
claimed.

Each marginal drop bounds the corresponding coordinate drop anywhere
in the simplex. The sum of two adjacent-drop bounds plus eta therefore
controls absolute table error. All 126 runs check these gaps and a
shifted logarithmic grid with up to 16641 test points. Maximum observed
relative error was below 6.73%. These comparisons use floating arithmetic.

## Fitting a probability law when rates are disclosed

On the 72 front-loaded and binary cases the fitter receives the five
rate pairs and knows the origin is available. It fits five weights by
least squares, assigns the remaining mass to the origin and rejects
singular systems, negative probabilities or a maximum discrepancy over
the final table greater than 2 eta. It consumes no new measurements.
All 72 passed, with maximum discrepancy below 0.00152 and maximum
held-out relative error below 0.001. At W=192 the three-batch fit and
validation took an additional 0.144 ms. No success guarantee for
arbitrary supports is implied. The first two models share both axis
laws and differ by more than 0.15 inside the simplex. They test why
the final product measurements matter.

The parent replay includes surface queries, endpoint tests and a
separate unequal-weight case. Negative residual and fitted-error
entries mean no law was returned. Only the front-loaded and binary
plans request a fit. All clocks include temporary allocation.

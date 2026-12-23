# The number of occupied components, by quadrature

`clusters.py` compiles `evidence.c`, computes the evidence of a two-component Gaussian mixture on the line for simulated data from one component, and prints the table of the chapter's section on finite sample sizes. The posterior quantities come from deterministic quadrature in the smaller weight and the two means. No Markov chain is used.

- Data: counts on a lattice of step 0.1, from a seeded generator, for sample sizes 10², 10⁴, 10⁶ and 10⁹ and the seeds 1 to 32. On this lattice the normal weights have the same normalisation for every mean in question, up to rounding. Data sets with one seed and different sizes are coupled.
- Model: two components with variance 1, independent means uniform on [−3, 3] and symmetric Dirichlet weights with parameter α.
- Printed: the mean over the data sets, with its standard error, of the posterior probability that one component receives all observations, for several choices of α, and of the posterior median of −2 log a / log n for the smaller weight a at α = 1/2. The last column is the limit. The chapter proves it for every row except α = 1. There α is fixed above 1/2, and the limit 0 follows from the second part of Theorem 1 of Rousseau and Mengersen (2011) under its conditions.

Run `python3 clusters.py` in this directory. It needs Python 3 and a C compiler named `cc`, and takes about 70 seconds of processor time, spread over all cores. The output must equal `clusters.txt`.

The arithmetic is floating-point, and the grids are fixed without an error bound. No proof in the chapter uses these numbers.

## The modes

`modes.py` checks the statements on modes and medians of the limit laws in the section on reading the reported number: with exact fractions for the coin-tossing law up to r = 80 and for finitely many components with integer parameter b up to 8 and up to 14 surplus components, and with 80 digits for the values b = j/20 up to 8 between the integers. The proofs do not use it.

Run `python3 modes.py` in this directory. It uses the standard library only and takes a few seconds. The output must equal `modes.txt`.

## The size threshold

`thresholds.py` simulates the rule that counts clusters with at least n^0.6 observations. It fits a Dirichlet process mixture of normal components with variance 1 to simulated data, by a blocked Gibbs sampler on 40 sticks. The base law is uniform on [-8, 8] and the prior of the concentration uniform on (0, 2]. It is written independently of the other programs here.

`thresholds_runs.txt` stores the outputs of all runs, one after the other. Each begins with a line `#` that gives the design, n, the seed, the number of sweeps and the starting point:

- designs r1, r2, r3, r2small, n = 100, 300, 1000, 3000, 10000, seeds 1, 2, 3, six data sets each, started at the true grouping, with 6000 sweeps, or 8000 for n of 3000 and more;
- for design r2 and seed 1, twice as many sweeps at n = 1000 and n = 10000, and at n = 1000 also a start with every group cut in two.

One run is short enough to repeat, in about 25 seconds. Its output must equal `thresholds_row.txt`, which is also part of the stored file:

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python thresholds.py r3 100 1 6 6000 truth

The others take up to about five minutes each, with other arguments in the same order. `python3 thresholds_summary.py` computes the numbers in the chapter from the stored outputs and must print `thresholds_summary.txt`.

The rows for n = 10000 are too favourable: with twice the sweeps the probability of the true number fell from 0.94 to 0.82 in the one case tested.

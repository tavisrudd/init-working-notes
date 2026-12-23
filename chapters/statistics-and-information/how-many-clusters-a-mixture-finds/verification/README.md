# The number of occupied components, by quadrature

`clusters.py` compiles `evidence.c`, computes the evidence of a two-component Gaussian mixture on the line for simulated data from one component, and prints the table of the chapter's section on finite sample sizes. The posterior quantities come from deterministic quadrature in the smaller weight and the two means. No Markov chain is used.

- Data: counts on a lattice of step 0.1, from a seeded generator, for sample sizes 10², 10⁴, 10⁶ and 10⁹ and the seeds 1 to 32. On this lattice the normal weights have the same normalisation for every mean in question, up to rounding. Data sets with one seed and different sizes are coupled.
- Model: two components with variance 1, independent means uniform on [−3, 3] and symmetric Dirichlet weights with parameter α.
- Printed: the mean over the data sets, with its standard error, of the posterior probability that one component receives all observations, for several choices of α, and of the posterior median of −2 log a / log n for the smaller weight a at α = 1/2. The last column is the limit. The chapter proves it for every row except α = 1. There α is fixed above 1/2, and the limit 0 follows from the second part of Theorem 1 of Rousseau and Mengersen (2011) under its conditions.

Run `python3 clusters.py` in this directory. It needs Python 3 and a C compiler named `cc`, and takes about 70 seconds of processor time, spread over all cores. The output must equal `clusters.txt`.

The arithmetic is floating-point, and the grids are fixed without an error bound. No proof in the chapter uses these numbers.

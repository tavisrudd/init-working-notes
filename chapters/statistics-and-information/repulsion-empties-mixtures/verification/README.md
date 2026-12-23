# Emptying, by quadrature

`emptying.py` compiles `evidence.c`, computes the evidence of a two-component Gaussian mixture on the line for simulated data from one component, and prints the table of the chapter's section on the number of occupied components. The posterior quantities come from deterministic quadrature in the smaller weight and the two means. No Markov chain is used.

- Data: counts on a lattice of step 0.1, from a seeded generator, for sample sizes 10², 10⁶ and 10⁹ and the seeds 1 to 48. On this lattice the normal weights have the same normalisation for every mean in question, up to rounding.
- Prior: symmetric Dirichlet weights with parameter α and means on [−3, 3] with density proportional to |t − s|^β. The six pairs (β, α) lie on both sides of the threshold (1 + β)/2.
- Printed: the slope in log n of the logarithm of the posterior probability that one component receives all observations, with its predicted value, and the mean posterior probability that the smaller weight exceeds n^(−0.3).

Run `python3 emptying.py` in this directory. It needs a C compiler named `cc` and takes about 90 seconds of processor time, spread over all cores. The output must equal `emptying.txt`. The printed digits are the same with and without the compiler option `-ffast-math`.

What it shows: agreement with the predicted exponents in these six cases, to about 0.01. The arithmetic is floating-point, and the grids are fixed without an error bound. No proof in the chapter uses these numbers.

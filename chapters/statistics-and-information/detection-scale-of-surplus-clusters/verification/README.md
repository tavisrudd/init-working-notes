# Simulations for the section on finite sample sizes

Floating-point quadrature and simulation, without error bounds. No proof uses the numbers. All seeds that were run are given.

## One surplus cluster in a Dirichlet process

`one_surplus_cluster.py MODE SEED DATASETS RHO LOG10N...` computes, for simulated data from N(0,1), the odds of two clusters against one per unit of concentration, to first order in the concentration. In mode `narrow` the second component has the true variance and any mean, so it can merge with the first. In mode `wide` it has variance RHO. The header of the program gives the formulas.

The data are not lists of n observations. They are independent Poisson counts on a lattice of step 0.02, so the sample size is Poisson with mean n.

`one_surplus_cluster.txt` stores the results of the runs below. It is not the raw output: `store.py FILE...` converts saved outputs to its lines. Lines `J` hold the value for each data set, lines `M` the medians for each mean of the wide component. The runs are

- `wide`, seeds 1 and 2, 200 data sets, RHO = 1.5, 2, 4, 8, sizes `3 6 9 12 15 18 21 24`;
- `narrow`, seeds 1, 2 and 3, 40 data sets, RHO = 1, sizes `3 6 9 12 15 18`, one run for each size.

A run takes up to a few minutes. For example

    uv run --no-project --with numpy==2.5.5 python one_surplus_cluster.py wide 1 200 4 3 6 9 12 15 18 21 24

Two short commands check the stored values and the table:

    uv run --no-project --with numpy==2.5.5 python replay.py      # recomputes some of the stored J and M lines, about 20 seconds
    uv run --no-project python summarise.py                       # prints summary.txt from the stored values

## A second program

`second_program.py` treats the same quantity with another discretisation, for sizes 10^3, 10^5, 10^7 and 10^9. The files `second_program_seed1.txt` and `second_program_seed2.txt` are the outputs of

    uv run --no-project --with numpy python second_program.py SEED 40 4 8

each stopped after 600 seconds, so their last rows are missing. The chapter uses the rows for variance 1 and 4 only. The slope quoted there is the difference of J between the largest and the smallest size, divided by the difference of log n. Its standard error combines the two errors in brackets in the same way. No short command replays these two files.

## Two fixed components

`two_component.py SEED DATASETS` treats data from N(0,1) and the model with components N(0,1) and N(0, rho) and Dirichlet parameter 1/log n. The stored outputs are for seeds 1 and 2 with 1500 data sets:

    uv run --no-project --with numpy==2.5.5 python two_component.py 1 1500
    uv run --no-project --with numpy==2.5.5 python two_component.py 2 1500

Each takes about 15 to 30 seconds on a machine with many cores, and about six minutes of processor time.

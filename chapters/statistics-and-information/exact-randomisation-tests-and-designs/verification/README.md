# Exact checks of the examples

`check_examples.py` checks the examples of this chapter in exact arithmetic: the seven splits of eight units and the outcome of the balanced test with five responders, the examples with four, nine, twenty-five and seven units, the graph on the integers modulo 13, the two-valued statistics on four points, and, for four units, the two forms of the recipe.

Run `uv run --no-project --python 3.14 python check_examples.py` in this directory. It uses the standard library only and takes a few seconds. The output must equal `check_examples.txt`, whose last line is `all checks passed`.

It also checks the eigenvalues of the balance relation for n up to 200, and the table of bounds at level 0.05.

`sparse_sets.cpp` is an exhaustive search for eight units. It gives the numbers 10, 11 and 14 in the example on the sizes with all balanced re-draws; the values 11 and 14 rest on it alone. Run `sh sparse_sets.sh`. It needs `g++` and takes a few seconds. The output must equal `sparse_sets.txt`.

`simulate_power.py` gives the simulated rejection rates, with a fixed seed. Run `uv run --no-project --python 3.14 --with numpy==2.3.5 python simulate_power.py`. It takes about a minute. The output must equal `simulate_power.txt`. The standard error is at most 0.008.

The theorems are proved in the chapter, and no proof uses these programs. Statistics are checked for examples only, not for all statistics. Not checked: the recipe for an experiment already run with more than four units, the largest balanced set for 25 units, the parameters (22,7,2), and the weighted p-value of the introduction. The known orders of Hadamard matrices and the theorem on Latin squares of order six are cited, not checked.

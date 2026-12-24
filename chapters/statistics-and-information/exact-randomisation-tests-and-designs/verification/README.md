# Exact checks of the examples

`check_examples.py` checks the examples of this chapter in exact arithmetic: the seven splits of eight units and the outcome of the balanced test with five responders, the examples with four, nine, twenty-five and seven units, the graph on the integers modulo 13, the two-valued statistics on four points, and, for four units, the two forms of the recipe.

Run `uv run --no-project --python 3.14 python check_examples.py` in this directory. It uses the standard library only and takes a few seconds. The output must equal `check_examples.txt`, whose last line is `all checks passed`.

It also checks the eigenvalues of the balance relation for n up to 200, and the table of bounds at level 0.05.

`sparse_sets.cpp` is an exhaustive search for eight units. It gives the numbers 10, 11 and 14 in the example on the sizes with all balanced re-draws; the values 11 and 14 rest on it alone. Run `sh sparse_sets.sh`. It needs `g++` and takes a few seconds. The output must equal `sparse_sets.txt`.

`simulate_power.py` gives the simulated rejection rates, with a fixed seed. Run `uv run --no-project --python 3.14 --with numpy==2.3.5 python simulate_power.py`. It takes about a minute. The output must equal `simulate_power.txt`. The standard error is at most 0.008.

`near_balance_small.py` belongs to the proposition on 10, 14 and 18 units. It tests the stored sets of 12, 15 and 19 near-balanced splits from the definition, and compares the last with the construction from the squares modulo 19. It makes no search. Run `uv run --no-project --python 3.14 python near_balance_small.py`. It takes less than a second. The output must equal `near_balance_small.txt`.

`design_partitions.py` checks the partitions in the section on tests without a coin, from the definitions and without a search: the planes on seven points, the partitions for 4, 8 and 12 units, for nine units in three arms, and into affine planes of orders 3 and 5. It also checks the test with sets of varying size and the graph on the integers modulo 13. Run `uv run --no-project --python 3.14 python design_partitions.py`. It takes about a second. The output must equal `design_partitions.txt`.

`design_partitions.json` holds the data of both programs. The six cells on seven points are due to Colbourn and Rosa and were printed by Swanson and Stinson (arXiv:1207.1336v1, Figure 1). The eleven relabellings of the plane of order five are Table 1 of Howe, Huffman, Kohlmeyer and Kruer (hexagon:2612.04216v1). The partition for 16 units with 4 treated is cited, not checked.

`runs/RUNS.json` has the commands, times and SHA-256 hashes of these two programs and their outputs.

The lower bounds for near-balanced splits of 10 and 14 units and the proofs for 12 units without a coin and for nine units in three arms use these two programs. All other theorems are proved in the chapter without a program. Statistics are checked for examples only, not for all statistics. Not checked: the recipe for an experiment already run with more than four units, the largest balanced set for 25 units, the parameters (22,7,2), and the weighted p-value of the introduction. The known orders of Hadamard matrices and the theorem on Latin squares of order six are cited, not checked.

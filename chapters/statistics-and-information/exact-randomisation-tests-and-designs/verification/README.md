# Exact checks of the examples

`check_examples.py` checks the examples of this chapter in exact arithmetic: the seven splits of eight units and the outcome of the balanced test with five responders, the examples with four, nine, twenty-five and seven units, the graph on the integers modulo 13, the two-valued statistics on four points, and, for four units, the two forms of the recipe.

Run `uv run --no-project --python 3.14 python check_examples.py` in this directory. It uses the standard library only and takes a few seconds. The output must equal `check_examples.txt`, whose last line is `all checks passed`.

The theorems are proved in the chapter, and no proof uses this program. Statistics are checked for examples only, not for all statistics. Not checked: the recipe for an experiment already run with more than four units, the largest balanced set for 25 units, the parameters (22,7,2), and the weighted p-value of the introduction. The known orders of Hadamard matrices and the theorem on Latin squares of order six are cited, not checked.

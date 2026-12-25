# Small cases and quoted numbers

`check_lists.py` checks, in exact arithmetic except where noted:

- the example of the introduction, position by position;
- all lists with the identity in the cyclic groups of order 2 to 7, in Z2 x Z2 and in S3, at all levels, by exhaustion over all sets: the range of the worst size, that one level decides, and the value for rotations;
- in the same groups, the classification of the lists that are as bad as possible at the strictest level;
- the example with four values and the sum of two of them;
- the constants for random permutations that are kept (floating point; for 100 permutations at level 5% the number is a lower bound from an upper sum);
- the eigenvalues for balanced relabellings for even sample sizes up to 60, and the numbers quoted for samples of 10 and 200;
- the sign flips from the Paley-Hadamard matrices of order 12 and 20, vertex by vertex for the lower bound;
- the matrix that shows that the exponent 2/3 is best possible, for one size;
- the length of list that the corollary on long random lists asks for (floating point).

Command, run in this directory: `python3 -B check_lists.py` (standard library, less than a second). The output must equal `check_lists.txt`. No proof uses this computation; Table 1 and the examples quote its numbers.

`runs/RUNS.json` holds the hashes.

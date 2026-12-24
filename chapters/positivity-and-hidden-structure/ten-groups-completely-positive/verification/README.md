# Computations

`check_ten_groups.py` checks finite facts of this chapter in exact arithmetic. No proof uses it.

1. The functions for the groups of order 27 are positive semidefinite, and their graphs have clique numbers 4 and 3. The matrix for the cyclic group of order 6 is positive semidefinite and is also a matrix on the symmetric group of order 6.
2. The generating sets in the table of excluded groups give connected triangle-free graphs that are not bipartite. For the cyclic groups of prime order it does this for 5 and 7.
3. The extreme rays of the cone of nonnegative symmetric positive definite functions, by the double description method, for the ten groups and the cyclic group of order 6. For the ten groups every ray comes from one subset. For the cyclic group of order 6 the only exception is (4, 3, 1, 0, 1, 3).
4. For both groups of order 6 every Cayley graph has clique number times coclique number 6.

Run `python3 -I check_ten_groups.py` (standard library, under a second). The output must equal `check_ten_groups.txt`. `runs/RUNS.json` holds the hashes.

# Computations

`check_twelve_groups.py` checks finite facts of this chapter in exact arithmetic. Only the remark on the imperfect sets rests on it. No proof uses it.

1. For each of the twelve groups and every connection set, clique number times independence number is the group order. The program also searches the graph and its complement for an induced cycle of odd length at least 5. By the strong perfect graph theorem the graph is perfect if and only if there is none.
2. The imperfect sets of the group of order 16 are exactly those described in the remark.
3. The five vertices named in the example on the dihedral group of order 8 form an induced 5-cycle.
4. The sets used for the groups of order 12 and 18 have clique numbers 2 and 3.
5. The independence and clique numbers of the two graphs in the example on single graphs.

The searches are exhaustive. The program lists all connection sets, and it uses that a Cayley graph is vertex-transitive, so that cliques, cocliques and cycles through the identity suffice.

Run `python3 -I check_twelve_groups.py` (standard library, a few seconds). The output must equal `check_twelve_groups.txt`. `runs/RUNS.json` holds the hashes.

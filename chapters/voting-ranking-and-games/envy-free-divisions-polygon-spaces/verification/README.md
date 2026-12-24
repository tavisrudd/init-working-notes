# Small cases

`check_identities.py` recomputes, in exact integers, the two worked examples of the chapter (four and five goods), and tests the identities of the chapter on random generic valuations with a fixed seed. There are 60 pairs of valuations for each number of goods from three to six, and 20 pairs for seven goods. The description of the cohomology ring is tested only for three to six goods, on the first 15 valuations each, with ranks modulo the prime 1000003. The Macaulay inequality is not tested, nor is the theorem on odd nondecreasing functions for functions that are not weighted games. The header of the script lists the tests. The intersection numbers are computed from the signed sum over short sets, the Betti numbers from Klyachko's formula, and the envy-free divisions are listed one by one.

No proof uses these computations.

- `python3 check_identities.py` (standard library, about two seconds); the output must equal `check_identities.txt`, with no violations.

`runs/RUNS.json` holds the hashes.

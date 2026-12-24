# Exact checks of small cases

`check_walls.py` works in integers and rational numbers.

- Part A takes 200 nonobtuse and 200 obtuse tetrahedra with rational vertices (seed 1). It finds the part of each wall that sees another wall by clipping a triangle, and compares the probability that two walls look at each other with the squared cosine: equal in the first case, at most equal and somewhere less in the second.
- Part B goes through all connected graphs with a cycle and 3 to 6 vertices, with edge labels 3, 4, 6 and infinity, that is, probabilities 1/4, 1/2, 3/4 and 1. It lists those with a 1-dependent random matching, by the sign of the only possible law. The list is the one in the theorem on the weaker conditions: cycles with all labels 3 and four more labelled graphs.
- Part C compares the generating function of the number of pairs with the characteristic polynomial of a Coxeter element for trees with all labels 3, at more points than the degree. For E8 the polynomial is the cyclotomic polynomial of order 30, and the probability of no pair is 1/256.

No proof uses these checks.

Command, about 15 seconds: `python3 check_walls.py` (standard library). The output must equal `check_walls.txt`. `runs/RUNS.json` holds the hashes.

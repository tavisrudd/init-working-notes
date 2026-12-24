# Patterns, hexads and mean waits

`check_patterns.py` checks finite statements of the chapter exactly, in integers and polynomials with rational coefficients:

- the five orthogonal patterns in twelve oscillators, by a run over all sign vectors, the two classes of sixth patterns, the group on the labels, and the single hexad among seven patterns;
- the hexads of the Paley matrix of order 12: they are the agreement sets of two columns, and every five rows lie in exactly one;
- the relations between the products of the pentagon system, and the identity with thirty minors, by expansion;
- the Gram determinants of the arcs and the two quartic forms;
- the fifteen tori of a hexad and the sign vectors in its span;
- the rank of the all-one vector and the ten products for five patterns, over all column counts for a few numbers of oscillators.

All these statements are proved in the text, and no proof rests on the program. It is an independent route.

`check_constants.py` computes the decimals of the integrals and the mean waits in floating point, with the quartic taken from the patterns and the resistance of the arcs from eigenvalues of the Hessian. It is tested on Watson's integral. It supports the decimals in the text and no proof.

Commands, a few seconds each:

- `uv run --no-project --with sympy==1.14.0 --with numpy==2.3.5 python check_patterns.py`, output `check_patterns.txt`
- `uv run --no-project --with numpy==2.3.5 python check_constants.py`, output `check_constants.txt`

`runs/RUNS.json` holds the hashes.

# Small graphs

`check_small_graphs.py` works in exact rational arithmetic and checks:

- for the graphs named in the chapter, a bracket of width 1e-7 around the critical base, with one positive eigenvalue at the lower end and at least two at the upper end;
- the identity used for the infinite strip, at three rational bases;
- for the cones over the Dynkin diagrams with up to eight nodes, that the Gram matrix is positive definite with the determinant of the root lattice, for each base vertex, and that the value 1/(2cos(π/h) − 1) lies in the bracket;
- for all connected graphs on 2 to 7 vertices, the finite criterion at the base 1.001, the list of blocks at the base 1.619, and the determinants of the blocks.

The brackets are certificates. The test on all graphs up to seven vertices has none. No proof uses these numbers.

Command, about two seconds:

- `uv run --no-project --with networkx==3.5 python check_small_graphs.py`; the output must equal `check_small_graphs.txt`

# Four points

`check_four_points.py` checks in exact rational arithmetic, for the section on four points of a metric space:

- the factorisation of the determinant with zero diagonal, at integer values;
- for all metrics on four points with distances from 1 to 6 and three bases, that one positive eigenvalue never occurs together with a failure of the inequality of strong hyperbolicity;
- the four free ends at the diamond, for bases just below 4 and at 4.

No proof uses it.

- `python3 -B check_four_points.py` (standard library, a few seconds); the output must equal `check_four_points.txt`

`runs/RUNS.json` holds the hashes.

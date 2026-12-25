# Certificates and finite checks

`nested_halving.py` proves the finite inequality behind the bounds 5/21 and 19/105 for two calibration points. It reads two certificates, `second-moment.json` and `third-moment.json`. Each holds a positive rational number and a rational symmetric matrix. The program checks in rational arithmetic that the matrix is positive definite, that the inequality holds for all 513 ways, up to renaming, to mark one point in each triple of five points, and that equality holds only for the three shapes of binary trees with five leaves. The header describes the file format. The step from this inequality to all rules is a proof in the chapter, not a computation. The method is that of Razborov's flag algebras.

`all_labelled_structures.py` checks the same two certificates by another route: all 59049 labelled structures without reduction by symmetry, the averages over all namings of the points straight from the definitions, and an elimination in the 27 x 27 matrix. It shares only the two JSON files and the description of a basis with the first program.

`five_vertex_tournaments.py` enumerates all tournaments on four and on five vertices. It gives the density 1/4 of Baber's hypergraph and shows that five vertices span 0 or 2 edges. The corollary on four calibration points uses it.

The certificates came from a numerical semidefinite solution that was corrected to exact rational numbers. How they were found does not matter for the check.

Commands, run in this directory (Python 3, standard library only, no packages):

- `python3 -B nested_halving.py` (less than a second); the output must equal `nested_halving.txt`
- `python3 -B all_labelled_structures.py` (about five seconds); the output must equal `all_labelled_structures.txt`
- `python3 -B five_vertex_tournaments.py` (less than a second); the output must equal `five_vertex_tournaments.txt`

`runs/RUNS.json` holds the hashes.

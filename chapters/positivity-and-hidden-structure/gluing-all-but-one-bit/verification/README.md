# Exact checks: sets of strings for three variables

Two programs, exact arithmetic, Python standard library only. They support the theorem on three variables, when sets suffice, in the parts on three letters and on alphabets with at least 3, 4 and 4 letters. No other statement of the chapter uses them.

`extreme_points.py` finds the extreme points of the polytope Q of all functions w on {0,1,2}^3 with 0 <= w <= 1 that are sums of three functions of two variables each. It starts from w = 0 and computes all neighbours of one member of each class, where a class is an orbit under renaming letters, permuting the variables, and w -> 1 - w. It stops when no new class appears. The graph of a polytope is connected, so the list is complete. This is an exhaustive computation without a shorter certificate. The result is compared with `extreme_points.json`: `den` is the common denominator, and `w` lists the numerators at 000, 001, 002, 010, and so on. The number of neighbours of w = 0 is 207, the number of facets that Eriksson, Fienberg, Rinaldo and Sullivant (Journal of Symbolic Computation 41, 2006, Table 1) give for the cone of pair tables with three letters.

`check_sets.py` verifies identities and does not search.

- `mixtures.json` writes each extreme point that is not a set, and also 1 - w, as a mixture of at most two sets plus nonnegative multiples of indicator functions of view cells. `orbit` is the position in `extreme_points.json`, and `flip` is 1 for 1 - w. A view cell `[v,[a,b]]` fixes the variables x and y (v = 0), x and z (v = 1), or y and z (v = 2) to a and b.
- For 3, 4 and 4 letters it checks the function w and the signed function rho printed in the proof.

Run from this directory. The output must equal the stored file and end with `failures 0`.

    python3 -B extreme_points.py    # extreme_points.txt, about 40 seconds
    python3 -B check_sets.py        # check_sets.txt, under a second

`runs/RUNS.json` holds the hashes.

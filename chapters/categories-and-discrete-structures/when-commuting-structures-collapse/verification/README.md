# Commuting operations in small cases

`check_small_cases.py` compares some statements of the chapter with full enumerations, in exact arithmetic. It uses the Python standard library only. No proof depends on it.

- Three points, operations p with p(x,x,y) = y = p(y,x,x): among all pairs of such a p and a commutative idempotent binary operation g, exactly one pair commutes. It is x-y+z and 2x+2y modulo 3.
- Three points, majority operations: none of them commutes with a commutative idempotent binary operation.
- Small groups: the cyclic groups of order 2 to 9, two elementary abelian groups, S_3, the dihedral and the quaternion group of order 8, and A_5. The program lists all binary operations f with f(x,x) = x that commute with the multiplication. A commutative one exists only for the abelian groups of odd order in the list, where it is the midpoint operation. None is a semilattice operation.

The search is complete: a backtracking over all values on three points, and over all images of generators for the endomorphisms of a group.

Run from this directory. It takes less than a second, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_small_cases.py     # check_small_cases.txt

`runs/RUNS.json` holds the hashes.

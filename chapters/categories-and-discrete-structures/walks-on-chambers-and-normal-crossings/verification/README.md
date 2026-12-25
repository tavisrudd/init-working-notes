# Path homology of small chamber graphs

`check_path_homology.py` computes regular path homology from its definition and compares it with the statements of the chapter. It uses the Python standard library only. No proof depends on it.

The arithmetic is exact, modulo the primes 2, 3 and 32003, so torsion of order divisible by 2 or 3 would show. The path chains with k steps are found as the kernel of the part of the boundary that leaves the walks, for k up to 3. This gives the Betti numbers in degrees 0, 1 and 2.

- Arrangements: lines in the plane with one or two triple points, three, four and five planes through a point, and the orderings of four items. Chambers are found from sample points, and their number is compared with the known one. The Betti numbers are compared with those of the normal-crossing locus. The dimensions of the groups of path chains are compared with the count that the decomposition into cubes gives.
- Buildings: the flags of the projective plane of order 2 and of the generalised quadrangle of order 2, with first Betti numbers 8 and 16.

Run from this directory. It takes about a second, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_path_homology.py     # check_path_homology.txt

`runs/RUNS.json` holds the hashes.

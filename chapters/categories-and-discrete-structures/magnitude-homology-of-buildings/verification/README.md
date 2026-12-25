# Magnitude homology of buildings in small cases

Two programs that work from the definition. They use integer arithmetic and the Python standard library only. No proof depends on them.

`check_ranks.py` lists all chains from one point up to a given length, computes the Betti numbers over the fields with 2, 3 and 32003 elements, and compares them with the stated ranks. An entry `(k,l):r` of the output says that degree k and length l have rank r.

- Coxeter groups: the hexagon, S_4, B_3, the affine group of type A_2, a group with m = 2, 3, ∞ and a right-angled group. For infinite groups only the elements up to the given length occur.
- Other buildings: four points at distance 1, the flags of the projective plane of order 2, the flags of the 3 x 3 grid (panels of 3 and of 2 chambers), and the edges of the tree with all degrees 3.
- The arrangement of four general planes in space, from a chamber with 3 walls and from one with 4 walls.
- The incidence graphs of two generalised polygons, m = 3 and m = 2, both with q = 2.

`check_products.py` tests the relations between products.

- In S_3, S_4 and B_3 both sides of the relation for nested sets K in J are evaluated on an explicit cycle, for every ordering of J. The same is done for disjoint commuting sets.
- For the flags of the projective plane of order 2 the relation for J = {s, t} and K = {s} is tested on a basis of all cycles of degree 3 and length 4, for all pairs of end points, together with the independence of the products.

Run from this directory. Each takes about a second. The output must equal the stored file and end with `failures 0`.

    python3 -B check_ranks.py        # check_ranks.txt
    python3 -B check_products.py     # check_products.txt

`runs/RUNS.json` holds the hashes.

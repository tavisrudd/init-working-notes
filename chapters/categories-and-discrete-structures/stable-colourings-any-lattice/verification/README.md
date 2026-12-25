# All stable colourings of small graphs

`check_stable_colourings.py` uses integer arithmetic and the Python standard library only. It lists all stable colourings (equitable partitions) of a graph. The method, and why the list is complete, are at the head of the file. Every partition found is tested against the definition.

- Part 1 builds the graph of the main theorem for eight lattices, and for one of them also the variant with fewer rules. It compares the number of vertices with the formula, and the stable colourings and their order with the lattice.
- Part 2 lists the stable colourings of the octagon with three chords. It then tests at least one graph from every isomorphism class with at most 7 vertices. None has exactly three stable colourings that form a chain.
- Part 3 tests the theorem on trees for all trees with 3 to 8 vertices, and lists the binary tree with 7 vertices.
- Part 4 proves the proposition on two regular graphs with 96 vertices, by the lemma "A certificate". It tests all 203 partitions coarser than the six blocks. It then shows that the remaining factor of the characteristic polynomial is irreducible over the rational numbers, from the degrees of its factors modulo two or three primes.

`regular96.txt` holds the two graphs. Each of the 96 lines after a name is one row of the adjacency matrix, in hexadecimal, first vertex first. Vertices 16i to 16i+15 form block i.

Only part 4 is used by a proof. Run from this directory. It takes about five seconds. The output must equal the stored file and end with `all checks passed`.

    python3 -B check_stable_colourings.py     # check_stable_colourings.txt

`runs/RUNS.json` holds the hashes.

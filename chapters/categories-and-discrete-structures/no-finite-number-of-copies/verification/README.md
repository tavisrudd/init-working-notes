# Compatible families for small algebras

`check_copies.py` works from the definitions, with integers and exhaustive searches, and uses the Python standard library only. No proof depends on it.

- Part A finds all homomorphisms from the first three powers of the three-element algebra to the algebra and compares them with the list in the theorem.
- Part B computes all homomorphisms between the test algebras from the multiplication table, writes down every condition on a compatible family, and counts the solutions on the second and the third power.
- Part C counts the homomorphisms from the first three powers of the unary algebra U_3 to U_3.
- Part D treats the fourth power of U_3. For each map F of the proof and each point b it lists the values at the atoms of the lattice of lifts of F that satisfy the relations used in the proof. The evaluation at b must be the only solution.
- Part E computes the copy number of every clone on two elements in Post's list, up to duality, that has generators of at most three variables, and compares it with the theorem. Of the four infinite series these are the members n = 2 and n = infinity.
- Part F counts the maps on the binary members of the clone of the theorem on a retract, for three elements, that commute with the unary members.

Run from this directory. It takes about ten seconds. The output must equal the stored file and end with `failures 0`.

    python3 -B check_copies.py     # check_copies.txt

`runs/RUNS.json` holds the hashes.

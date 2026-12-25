# Small reflection groups with all reflections as generators

`check_reflections.py` works from the definition of magnitude homology. It uses integer arithmetic and the Python standard library only. No proof depends on it.

- Part A lists all chains from the identity up to a given length and computes the ranks over the fields with 2, 3 and 32003 elements. An entry `(k,l):r` of the output says that degree k and length l have rank r. For S_3, S_4, B_2, B_3 and two dihedral groups the ranks must be those of the theorem, with nothing for k different from l. For H_3 and D_4 the only ranks off the diagonal in the range are 4 in degree 2, length 3, and 2 in degree 2, length 4. On the diagonal the Euler characteristic is compared.
- Part B counts, for every element w of reflection length at least 3, the classes of reflections below w that occur in the lemma on relations of high degree. The groups are S_5, B_4, H_3, D_4 and F_4.

Run from this directory. It takes about two seconds. The output must equal the stored file and end with `failures 0`.

    python3 -B check_reflections.py     # check_reflections.txt

`runs/RUNS.json` holds the hashes.

# Counting sieves

`check_sieves.py` builds the shape categories I_0, I_1, I_2 of the chapter from their definition and counts the sieves on every object, by closing sets of arrows and again by the formula of the lemma on counting sieves. It uses the Python standard library only.

- I_2 has 1286 objects, and an object has at most 40 sieves. The upper bound 40 for the number of sieves needed for 2-types rests on this enumeration. It is complete: the objects are listed from the definition, and the sieves on each are all unions of sieves with one generator.
- The numbers 5 and 13 for I_0 and I_1 are proved in the text. The program confirms them.
- The numbers 5, 19 and 167 of simplicial complexes on subsets of 2, 3 and 4 vertices are counted as well.
- For I_1 the homology of the category of elements of the square of the presheaf of sieves is computed in degrees 0 and 1 over the field with 1000003 elements. It is that of a point, as the chapter proves. No proof uses this computation.

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_sieves.py     # check_sieves.txt

`runs/RUNS.json` holds the hashes.

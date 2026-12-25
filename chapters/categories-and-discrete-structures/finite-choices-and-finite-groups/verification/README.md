# Finite choices: one prime, six, and three, five and thirteen

No proof of the chapter depends on this program. It uses exact arithmetic and the Python standard library only.

A finite group acts without a fixed point on n points if and only if n is a sum of indices of proper subgroups. `check_examples.py` uses this in three places.

- Example "Three, five and thirteen": it lists all subgroups of the group of order 56 of the maps x -> ux+v of the field with 8 elements, and checks that no subgroup acts without a fixed point on 3, 5 or 13 points and that the whole group does on 15 points.
- Example "Six": it lists the integers n from 2 to 300 that are not sums of integers m >= 5 prime to 6.
- Corollary "One prime": for the primes p up to 23 and all n from 2 to 300 it checks that the arithmetical conditions under which the proof gives a group fail exactly for n = p, and for n = 4 when p = 2.

Each part goes through all cases in the stated range. A failure stops the program with an error.

Run from this directory. It takes a few seconds, and the output must equal the stored file.

    python3 -B check_examples.py     # check_examples.txt

`runs/RUNS.json` holds the hashes.

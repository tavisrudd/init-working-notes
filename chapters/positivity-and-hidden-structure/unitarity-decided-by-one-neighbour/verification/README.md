# Character tables of six exceptional groups

These programs support one step of the chapter: the proof of sufficiency for the types H3, F4, H4, E6, E7 and E8. No other proof given in the chapter rests on computation. The quoted theorem on positive definite powers, from Chapter D10 of these notes, rests for the same six groups on lists of roots that were computed there. Part (a) of the theorem on the two tests, the rule for positive definite powers and the random flats use it; the programs for it belong to that chapter. All arithmetic is exact.

- `character_tables.g` runs in GAP with the package CTblLib. For H3, F4 and H4 it builds the group from its Cartan matrix and computes the table. For E6, E7 and E8 it takes the table from the library. The reflection representation is identified by its values on the reflections. For each nontrivial irreducible character the output has one line: the word `tau`; the degree; the scalar N of the sum of all reflections; the largest N at a constituent of the product with the reflection representation; and the scalar of -1, which is 0 if -1 is not in the group. The output `character_tables.txt` was made with GAP 4.15.1. Two lines at its top are a message about a missing package that is not used.
- `filter.py` goes through all these characters and all possible parameters below 1/2 and applies the four conditions of the proof in turn. The last column must be 0. The lists of degrees and of proper irreducible parabolic subgroups are written in the program.
- `identities.py` tests the table by identities that hold for the full list of irreducible characters. The column with the largest N at a constituent has only a one-sided test. For it the GAP program is trusted.

Run from this directory. The two Python programs need only the standard library and take less than a second. The outputs must be equal to the stored files.

    gap -q character_tables.g    # character_tables.txt, a few seconds, not needed for the other two
    python3 filter.py            # filter.txt
    python3 identities.py        # identities.txt

`runs/RUNS.json` holds the hashes.

# Induced hyperplanes, divisors and scalars

All arithmetic is exact. The programs need Python 3 and its standard library only.

- `hyperplanes.py` lists the hyperplanes that the reflection arrangement induces on the flats used in the chapter, with the types of their parabolic subgroups, for each class of flats of the type. It adds the lower bounds for the lowest degrees and compares the sum with K/m - r/2. The columns of `hyperplanes.txt` are: group, m and type of the flat; hyperplanes with a positive bound; the other hyperplanes; the sum; K/m - r/2; the comparison. H2 stands for the dihedral group I_2(5). The table of the chapter is read from this file. In the row for H4 and m = 5 the two numbers are equal, and the chapter closes this case by an argument with the element -1.
- `lists.py` checks finite statements that the chapter also proves by hand: the lists of m for the exceptional groups with the subgroups that exclude the other divisors, the scalars on quadratic forms, the fractions a/m that remain in the classification, the inequalities for types A, B and D in a finite range of ranks, and the comparison with the degrees.

Run from this directory. Together they take about ten seconds, and the outputs must be equal to the stored files.

    python3 hyperplanes.py    # hyperplanes.txt
    python3 lists.py          # lists.txt

`runs/RUNS.json` holds the hashes.

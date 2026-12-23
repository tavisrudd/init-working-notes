# Computations for this chapter

- `estimates.py` gives the equations of degree 3, 5 and 7 for the estimated odds ratio in three small data sets, and their Galois groups over the rational numbers. The arithmetic is exact. The groups are computed by the program PARI. The estimate is computed a second time by Newton iteration in floating point.
- `franel.py` checks, in exact symbolic arithmetic, the one identity of rational functions that the lemma on the density for three players uses, and the passage from Franel's recurrence to the differential equation.
- `shares.py` computes, in floating point and without error bounds, the share of each solution in two exact counts. No proof uses it.

The first lines of each script say what it computes and give the command. The outputs must equal `estimates.txt`, `franel.txt` and `shares.txt`. The theorems of the chapter are proved for all data and do not use the three data sets.

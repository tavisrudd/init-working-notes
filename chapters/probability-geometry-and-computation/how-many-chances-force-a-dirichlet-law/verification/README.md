# Exact checks of examples and identities

`check_chances.py` checks, in exact fractions:

1. the moments of orders 0 to 4 in the example with two values of the chance of a colour, three sample points: orders 0 to 3 agree with those of Beta(2,2), and the fourth is 179/1260 and not 180/1260;
2. the count behind the theorem on right chances and another law, for 3, 4 and 5 cells: the rule is applied literally to all distributions of up to 5, 6 and 7 points over the cells;
3. the example with one die: the law of the three labels and the moments of the share for three choices of the masses of the cells, among them the third moment 33/128;
4. the formula for the functional in the section on the open case, for 2 to 8 sample points and five values of z;
5. the distances and moments in the proof on chances that are nearly right, for four values of z.

It does not check the lemma on a rule inside the last gaps, nor general parameters. No statement of the chapter rests on this program: all proofs are in the text.

Command, run in this directory: `python3 -B check_chances.py` (standard library, less than a second). It stops with an error if a check fails, and the output must equal `check_chances.txt`.

`runs/RUNS.json` holds the hashes.

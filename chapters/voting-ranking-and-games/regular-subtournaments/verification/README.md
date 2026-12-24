# Small cases

`check_regular.py` checks in exact arithmetic: the largest numbers of regular sets, of copies of the carousels and of all nonempty regular sets, over all tournaments with 3 to 6 vertices; the number of regular sets of each odd size in the carousels with 3 to 13 vertices; the largest number of alternating transitive sets over all tournaments with 2 to 5 vertices and all colourings with two colours; the count for the transitive tournament with alternating colours up to 12 vertices; and the identity over the cores for all tournaments with 3 to 5 vertices, with the cores of the example in the introduction.

No proof uses these numbers.

- `python3 -I check_regular.py` (standard library, about ten seconds); the output must equal `check_regular.txt`

`runs/RUNS.json` holds the hashes.

# Small cases, checked by complete enumeration

`check_small_cases.py` lists all sets of results of small round robins, and of a few other schedules, and compares the statements of this chapter with the counts, in integers and fractions. It covers

- the example with four players, and the scores 3, 2, 5, 2 with one draw
- the formula for the direct game and the odds without draws, with their strict forms, up to six players
- the direct game with draws, for each number of draws, up to five players
- the odds for the draw parameters 2, 5/2 and 7, up to five players
- orders inside groups and outcomes of rounds, up to six players
- direct matches of two and three games, with the hypergeometric law
- the move of a point, for winning probabilities that do not come from strengths, and the example with rare draws

No proof uses it.

Command, standard library only: `python3 check_small_cases.py`; the output must equal `check_small_cases.txt`, and its last line must be `all lines together: failures 0`.

`runs/RUNS.json` holds the hashes.

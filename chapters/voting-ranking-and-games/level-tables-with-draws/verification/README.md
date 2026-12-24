# The computation for few players, and small checks

`exact_window.py` belongs to the theorem on three to six players (evidence name `exact-window`). For each n it lists all tables up to order and all pairs of players with both neighbours possible (the table itself is then possible too, as the proof says), and forms the difference of the two sides, a polynomial in the draw parameter with integer coefficients. In exact integer and rational arithmetic it checks that each difference is identically zero, or equal to the stated polynomial, or positive on the whole interval by positive Bernstein coefficients on a finite subdivision. The output must say `not certified 0` and three times `True` for each n. The Bernstein coefficients are the certificate. They are recomputed in each run, which takes about a second.

`check_examples.py` checks in rational arithmetic the example with three players, levelling for two to five players, the factor for tournaments without draws and its equality case, the exchange among three players, the football example, and the decimals. No proof uses it.

Commands, standard library only:

- `python3 exact_window.py 6`; the output must equal `exact_window.txt`
- `python3 check_examples.py`; the output must equal `check_examples.txt`

`runs/RUNS.json` holds the hashes.

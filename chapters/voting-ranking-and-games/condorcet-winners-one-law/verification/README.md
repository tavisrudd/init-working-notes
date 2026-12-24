# Numbers quoted in the chapter

No proof uses these numbers. `check_law.py` computes:

1. the probabilities of the example with three candidates, in rational arithmetic, for up to four voters also by enumeration of all profiles;
2. the quotients of the formula and the probability for three, four and five voters, by numerical integration over the scores of one candidate, without the coordinates used in the proof;
3. the same quotients for larger electorates with log m = n, by simulation with a fixed seed and standard errors;
4. the constants for two and four voters of fixed even electorates;
5. the thresholds for supermajorities, from the equations for a stationary point, and then the sign of the exponent on both sides of each threshold, from its definition on a grid.

Parts 2 to 5 are double precision without an error bound, and there is no certificate for them.

- `uv run -q --no-project --with numpy==2.5.5 --with scipy==1.18.1 python check_law.py 150 5` (about forty seconds); the output must equal `check_law.txt`

`runs/RUNS.json` holds the hashes.

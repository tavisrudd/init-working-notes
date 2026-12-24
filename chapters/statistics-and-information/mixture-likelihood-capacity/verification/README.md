# A million observations: the numbers

`check.py` proves the numbers of the section "A million observations" from `certificate.json`. It needs Python 3 and its standard library, and takes about three seconds:

    python3 check.py

The output must equal `runs/check.txt`, and `runs/RUNS.json` holds the hashes of the program, the input and the output. Lower bounds are printed rounded down and upper bounds rounded up. Every real number is an interval with integer end points in units of 2^-240, and every operation rounds outwards. The logarithm-free form of each inequality is compared at the end points. The program checks:

1. an enclosure of the capacity C for W = 2 and B = 3, by the arithmetic-geometric mean;
2. that 17 free points, and 33 original observations, give an error of at most 0.01 for every set of a million observations, by the bounds in the proof of the theorem on worst-case data;
3. that the stored data with 24 values need all of them, and that the stored data with 12 values need at least 12 free points, by the lemma on lower bounds for given data;
4. that the two stored rules, with 15 points and with 21 recorded values, keep the stored data set of the example to within 0.01, by the lemma on certificates. The weights are positive and add up to a million exactly.

What is trusted: the four statements quoted from the text, `check.py`, and the integer arithmetic of Python.

`certificate.json` holds the data and the rules as integers with their units. `search.py` found them, in floating-point arithmetic with 60 digits and with a numerical minimiser. Nothing rests on it, and another version of the libraries may find other rules:

    uv run --no-project --with mpmath==1.3.0 --with numpy==2.5.5 --with scipy==1.18.1 python search.py

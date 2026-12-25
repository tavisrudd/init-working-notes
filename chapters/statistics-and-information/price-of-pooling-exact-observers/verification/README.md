# The price for three worlds

One result of the chapter, the theorem on three worlds, uses a finite list of rational numbers. Nothing else rests on a computation.

| File                     | Content                                                                                      |
|--------------------------|----------------------------------------------------------------------------------------------|
| `three_worlds.py`        | the checker; its header says what is verified                                                |
| `three_worlds_cert.json` | dual tables for the lower bound, and a law of a random function at each vertex               |
| `three_worlds.txt`       | expected output of the check                                                                 |
| `runs/RUNS.json`         | hashes of the program, the list and the output                                               |

Check, a few seconds, Python 3.10 or later, standard library, rational arithmetic:

    python3 -B three_worlds.py --check three_worlds_cert.json

The output must equal `three_worlds.txt`. The parts LOWER, UPPER and WALLS are used by the proof. MATCH is a consistency test.

The check does not prove that six cells are enough, nor that a table for each generator of the cone of costs is enough. Both are proved in the text.

The list was found with `--make`, which uses floating-point linear programming (numpy, scipy) and rounds to fractions. The check does not trust this step.

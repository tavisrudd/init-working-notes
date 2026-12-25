# All lost boards of side 2 and 3

`boards.py` finds the causes and responsibilities of every lost board of side 2 and 3 directly from the definitions, in exact arithmetic with the Python standard library. It checks that the sites in blocks are the sites on chordless closed paths from top to bottom, that the original causes are the closed sites, and the exact identity for the number of closed sites. It prints the means quoted in the remark "Small boards" and the table of the nine-cell board in the introduction.

Run `python3 -B boards.py`. The output must equal `boards.txt`. The program is a complete enumeration, so there is no separate certificate. `runs/RUNS.json` holds the command and the SHA-256 of program and output. No proof uses the computation.

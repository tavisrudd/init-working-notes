# Least width for small cases

`least_width.py` finds, by exhaustive search in exact arithmetic, the least width of a machine that adds N numbers to within delta when every number is a multiple of 1/g. The search domain is the list `CASES` in the program, with N from 2 to 7. The header of the program says which machines may be left out of the search and why.

Run `python3 least_width.py` in this directory. It takes about ten seconds, needs only the standard library, uses no random numbers, and the output must equal `runs/least_width.txt`. Each line of the output is one case with

- the lower bound of the chapter, the least width, and the number of states of the counter;
- a machine of the least width, as a list of intervals for each time;
- for one state less, the list of all layers that remain at each time, up to layers that are no better than a listed one. The list stops before time N.

`python3 least_width.py --check` verifies the stored output without a search, in a few seconds: it tests the machine, tests that every way to continue a listed layer is no better than a listed layer at the next time, and runs the counter of the chapter on every stream of grid inputs. `runs/RUNS.json` records the command and the SHA-256 of the program and the output.

The least width on a grid is at most the least width for real inputs. The table does not test the lower bound of the theorem for large N, and no proof uses it.

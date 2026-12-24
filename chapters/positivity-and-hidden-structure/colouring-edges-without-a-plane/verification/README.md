# Stored tight edge colourings

`solutions/` holds, for each case of the theorem on small degrees and for the orders 17, 19 and 23 in the theorem on twice a plane order, the maps M and the lines D on the complete graph with rm+1 vertices. `split_m.json` and `few_m_k.json` have r = 2, and `lines_3_m_k.json` have r = 3. For r = 2 a line is the index of a pair in the order 01, 02, 03, 12, 13, 23. For r = 3 the index is 3·direction + offset.

For m = 10, 12, 14, 15, 18 and 20 the text imports the existence of enough orthogonal Latin squares of order m from published sources. No squares of these orders are stored here, and for these cases the program tests the conditions of the lemma only.

`check_solutions.py` tests

- for m a prime power and m = 6, that the partitions, built from finite fields or the cyclic square, are orthogonal, line by line;
- conditions (1), (2) and (3) of the lemma on split lines for every vertex and every edge;
- in the same cases, for two edges of each graph, over all shifts and all lines, that there is exactly one common colour and that all colours are equally frequent;
- in the same cases, one random draw of all sources on each graph: one common colour at every edge, and a proper colouring;
- the difference sets for 25 ≤ n ≤ 400 (for larger n the text gives the reason);
- the share of the orders up to 10^6 that the theorem of Bruck and Ryser excludes, and the constant 79.

It uses integers and the Python standard library only, and no solver. The solutions were found by a satisfiability solver. The search is not part of the evidence.

Command, about a second: `python3 check_solutions.py`; the output must equal `check_solutions.txt`.

`runs/RUNS.json` holds the hashes.

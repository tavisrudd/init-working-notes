# Relations among the cycles of small digraphs

`check_cycles.py` tests the statements of the chapter on small digraphs. All arithmetic is exact, and it uses the Python standard library only. No proof depends on it.

The digraphs are all strongly connected ones on 3 vertices with at most 2 parallel edges, all on 4 vertices without parallel edges, all unions of two directed cycles that each pass through all of 5 or 6 vertices, and random ones on 5 or 6 vertices with loops and parallel edges (fixed seed).

- Generation: the program lists the cycles, finds the weak double cycles by contraction, and reduces their relations over the integers with pivots 1 and -1 only. When there are as many pivots as the rank of the group of all relations, the relations of the weak double cycles generate that group.
- Independence: it is compared with the absence of weak double cycles, and with the reduction by loops and contractible edges in two different orders.
- Constant functions: whether weights modulo 2, 3 or 5 can give every cycle weight 1 is decided by elimination and compared with the condition on k - 2.
- Saturation: the cycles and the decompositions in the example with 4 vertices and 8 edges are listed.

The control lines count the digraphs for which generation fails when the relations with k = 2, or those with k ≥ 3, are left out.

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_cycles.py     # check_cycles.txt

`runs/RUNS.json` holds the hashes.

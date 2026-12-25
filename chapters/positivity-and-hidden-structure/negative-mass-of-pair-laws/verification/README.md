# Exact checks: signed recipes for three graphs, and one range for K_{3,3}

`certificates.json` holds the recipes that prove the upper bounds 5/4 for the 3-sun (a triangle with a further triangle on each edge), 20/21 for K_{3,3} and 5/4 for the wheel with four spokes. They are the tables of the chapter. A word such as `1325` is a walk in the graph and stands for the lift of its last vertex that is reached from a fixed lift of its first vertex. The words of one block have the same first letter, and `|` separates blocks.

`check_certificates.py` checks them in exact rational arithmetic, with the Python standard library only. It does not solve or search.

- Walks: it prints the table for each graph with the column sums, averages the recipe over the automorphisms of the graph, and tests the law of the displacement of every edge.
- Laws: it takes random compatible pair laws with two letters, rational entries and unequal marginals (fixed seed), builds the signed joint law from the recipe, and compares all pair marginals.
- Residues: for k = 2 to 7 it runs over all points of the family used for the lower bound 5/4 and finds the exact range of the edge function S. The least value is 5k-3 and the greatest at most 9k-3, as in the proof.

The upper bounds rest on the first check, which can also be done by hand from the tables. No proof depends on the other two.

`check_k33.py` is part of the proof of the lower bound 22/25 for K_{3,3}. The proof defines an edge function F for every even k and shows that F + 32/k takes no other values than for k = 2, 4, ..., 18. The program evaluates F + 32/k at all points for these nine k, in integers, and finds that it lies between 176 and 376. One variable is set to 0, because F does not change if one element is added to all variables. This is a complete evaluation, so there is no shorter certificate.

Run from this directory. Each program takes a few seconds, and its output must equal the stored file and end with `failures 0`.

    python3 -B check_certificates.py     # check_certificates.txt
    python3 -B check_k33.py              # check_k33.txt

`runs/RUNS.json` holds the hashes.

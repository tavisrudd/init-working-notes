# Exact checks on transitive graphs

No proof uses these checks. Both programs work with integers and fractions. For a finite graph, a base q > 1 is good exactly if an integer matrix made from the distances is positive definite, and this is decided by its pivots. The programs are themselves the exact check, so there is no separate certificate.

| File                         | What it checks                                                                                                                                                                                                  |
|------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `check_cayley_graphs.py`     | the theorem on transitive graphs, for all symmetric generating sets of the groups listed and all connected circulant graphs with 3 to 15 vertices; the two generating sets with the largest finite value, in a ball of radius 3 |
| `check_transitive_graphs.py` | the theorem on transitive graphs, for named graphs such as the Petersen and Coxeter graphs, with transitivity verified by isomorphism search                                                                       |

Commands, a few seconds each:

| Command                                                                         | Output                        |
|---------------------------------------------------------------------------------|-------------------------------|
| `uv run --no-project --with networkx==3.5 python -B check_cayley_graphs.py`     | `check_cayley_graphs.txt`     |
| `uv run --no-project --with networkx==3.5 python -B check_transitive_graphs.py` | `check_transitive_graphs.txt` |

`runs/RUNS.json` holds the hashes of programs and outputs.

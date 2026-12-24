# Exact checks for the gap between parallel and crossing connections

All programs use integers and fractions only.

Two theorems rest on a computation: the one on at most five inner vertices and the one on at most five core vertices. The gap theorem, its simple form, the product formula for two networks and the bound for a cut by two opposite terminals have proofs by hand and use no computer.

## The two enumerations

`inner_vertices.rs` treats graphs with at most five inner vertices. It generates all simple triangulations of the 4-gon and of the triangle by inserting vertices of degree three, four and five. It runs over all subgraphs with inner degrees at least three, sums over all divisions of the edges between two layers, and tests every coefficient in q. In its output, N-AB is the polynomial for R - P(ij|kl)P(il|jk), M and M' are the two 2 by 2 minors, and M3, M3', M3'' are the form for three terminals in its three rotations. The bound R >= 0 is the row N.

`hyper_faces.rs` treats the core of a graph with networks hidden behind three vertices. It generates the same triangulations of the 4-gon by flips and runs over all sets of faces, used as hyperedges, together with all sets of edges that are not sides of these faces. The theorem uses the coefficients in q - 1. Some coefficients in q are negative as soon as there is a hyperedge, and the output says how many cases have one.

Both programs stop if the number of triangulations with labelled terminals differs from the entry A146305 of the OEIS, or if a division by q - 2 leaves a remainder. The search is complete by the lemmas in the text. There is no certificate shorter than the enumeration.

The cases with at most four inner vertices are replayed by the commands below. The case of five inner vertices is recorded in `runs/` and not replayed: sixteen parts of about one minute for `hyper_faces.rs` and three parts of about two minutes for `inner_vertices.rs`, on one core. For example, `sh replay.sh hyper_faces 5 3 16` repeats the part `runs/hyper_faces_5_3.txt`, and `sh replay.sh inner_vertices 5 0 3` the part `runs/inner_vertices_5_0.txt`. `check_records.py` reads all outputs and checks that every part is there once and reports no forbidden negative coefficient.

## Commands

| Command                                                                          | Output                  | Time       |
|----------------------------------------------------------------------------------|-------------------------|------------|
| `sh replay.sh inner_vertices`                                                    | `inner_vertices.txt`    | 5 seconds  |
| `sh replay.sh hyper_faces`                                                       | `hyper_faces.txt`       | 15 seconds |
| `python3 check_records.py`                                                       | `check_records.txt`     | 1 second   |
| `uv run --no-project --with numpy==2.5.5 python check_small_cases.py`            | `check_small_cases.txt` | 1 second   |
| `python3 check_networks.py`                                                      | `check_networks.txt`    | 10 seconds |
| `python3 check_identities.py`                                                    | `check_identities.txt`  | 1 second   |

The first two need the Rust compiler `rustc` and no packages.

`check_small_cases.py` and item 1 of `check_networks.py` repeat the smallest cases of the two enumerations without any reduction. The rest of `check_networks.py` and `check_identities.py` tests the formulas and inequalities that are proved by hand, on small examples, and the numbers in the introduction. No proof uses them.

`runs/RUNS.json` holds the hashes of programs and outputs.

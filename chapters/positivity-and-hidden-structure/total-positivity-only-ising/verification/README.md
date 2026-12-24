# Exact checks for boundary connections in planar random-cluster models

All programs use integers and fractions only.

One result rests on a computation. In the theorem on three by three minors, the case q > 2 uses one coefficient of a polynomial and a comparison of exponents. `check_minors.py` computes both by enumerating the 128 edge sets of the hexagon with one chord. It also checks the formula for the hexagon and the numbers in the introduction, and prints a choice of odds with a negative determinant for q = 3.

`four_vertices.py` does the count for the 32 graphs on the four terminals in the proposition on reductions.

`check_face_sum.py` supports no proof. It checks the sum over faces in the proof of the slope theorem on a hexagon with a chord, for six points, and the sign count on all noncrossing partitions of up to eight points.

| Command                                                                                                                                        | Output                |
|------------------------------------------------------------------------------------------------------------------------------------------------|-----------------------|
| `uv run --no-project --with sympy==1.14.0 python check_minors.py`                                                                               | `check_minors.txt`    |
| `python3 four_vertices.py`                                                                                                                     | `four_vertices.txt`   |
| `python3 check_face_sum.py`                                                                                                                    | `check_face_sum.txt`  |

Each command takes less than a few seconds. `runs/RUNS.json` holds the hashes.

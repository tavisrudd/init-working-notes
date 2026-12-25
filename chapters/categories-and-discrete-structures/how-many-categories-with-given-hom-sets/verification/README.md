# Certificates for the values of Λ(h), and small counts

All programs use exact integers and rational numbers, and the Python standard library only. Each stops with an error if a check fails. Run them from this directory. The certificates take a few seconds, the small counts less than a minute. The output must equal the stored file.

    python3 -B check_triangles.py $(ls certificates/triangle-*.json | sort -V)    # check_triangles.txt
    python3 -B check_paths.py $(ls certificates/path-*.json | sort -V)            # check_paths.txt
    python3 -B check_vertex.py                                                    # check_vertex.txt
    python3 -B check_small_counts.py                                              # check_small_counts.txt

| Program                 | What it proves                                                                                                                              | Used in the chapter for                                                                                         |
|-------------------------|---------------------------------------------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------|
| `check_triangles.py`    | The triangle certificates for h = 2 to 7: positivity of the matrix, slack ≥ 0 on every coloured triple, and the full list of triples with slack 0 | the upper bounds for h = 2 to 7, the statement about equality for h ≤ 6, and through it the structure theorem |
| the same, `*-at-most`   | The same with two more symbols, for hom-sets without products through the net and for empty hom-sets                                         | hom-sets of size at most h, h = 2 to 7                                                                          |
| `check_paths.py`        | The path certificates for 19 sizes from 8 to 32: positivity of O + X and O − X, and s > 0 outside the values g, g + 1. It also encloses e for 7 ≤ h ≤ 32 | the values and optimal patterns for these sizes, and the two tables                                    |
| `check_vertex.py`       | The inequality Ψ(i, j) ≤ (3/2) n² log h with its cases of equality, for h = 2 to 6                                                          | the lemma that bad objects are rare                                                                             |
| `check_small_counts.py` | The number of categories with N = 2 to 5 objects, all hom-sets of size two and no distinct isomorphic objects                               | the table of small counts; no proof uses it                                                                     |

## Certificates

Each certificate is a pair of symmetric matrices with rational entries over a common denominator, stored as lower triangles. The format is described at the top of the program that reads it. Logarithms are replaced by rational intervals that are proved to contain them. For a triangle certificate the slack of a triple is an integer linear form in 1, log 2, ..., log h. It is accepted as zero only if all coefficients vanish. On the values g and g + 1 of a path certificate the slack is given by an identity that is proved in the chapter, and the program only tests that its intervals agree with it.

The certificates were found by semidefinite programming in floating point. That search is not part of the proof.

## Small counts

There is no certificate for a count. The program lists all solutions of the conditions in Allouch's normal form (arXiv:1205.5332, Theorem 3.4) by backtracking. For N = 5 it extends one representative of each orbit of solutions for N = 4. The isomorphism classes are counted by Burnside's lemma.

`runs/RUNS.json` holds the hashes of programs, certificates and outputs.

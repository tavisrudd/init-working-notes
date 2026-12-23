# Computations for this chapter

`relaxation_times.py` computes the numbers in the table of the last section, in floating-point arithmetic and without error bounds. No proof uses them. It has four parts, and each prints the text of one file here.

| Part        | Output          | Content                                                                                   |
|-------------|-----------------|-------------------------------------------------------------------------------------------|
| `constants` | `constants.txt` | the constants of the two tangent conics, by quadrature or series and in closed form       |
| `conics`    | `conics.txt`    | the smallest nonzero eigenvalue for the two conics, on two grids                          |
| `trap`      | `trap.txt`      | the smallest odd eigenvalue for the local model of the trap in dimension four             |
| `mixture`   | `mixture.txt`   | the smallest odd eigenvalue for posteriors of simulated data, median over 21 data sets    |

Run, with `PART` one of the four names,

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 --with pyamg==5.4.1 python relaxation_times.py PART

The first lines of the program describe the reductions, the grids and the seeds. The output is rounded, and must equal the file.

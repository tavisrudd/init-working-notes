# Computation for this chapter

`surface_gaps.py` computes the numbers in the table of the last section, in floating-point arithmetic and without error bounds. No proof uses them.

It treats two losses on the unit sphere, `(x_1 x_3 (x_1 - x_3))^2` and `x_3^4 (x_1^2 + x_3^2)`, for n from 10^2 to 10^7. For each it prints the
least nonzero eigenvalue on functions that are odd in `x_2`, on two grids, the local exponent on the finer grid, and the same eigenvalue on even
functions. The odd eigenvalue is the smaller one in all cases. The table uses the finer grid.

Run

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python surface_gaps.py

It takes about a minute. The output must equal `surface_gaps.txt`. The first lines of the program describe the reduction and the grids. The start vector is seeded.

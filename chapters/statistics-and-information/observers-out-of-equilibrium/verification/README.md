# The correlation in the slow limit

No proof in the chapter uses this computation.

`corner_correlation.py` computes the number ϱ of the corollary on the regular simplex, about 0.43124078. It solves a linear partial differential equation for a Laplace transform with a sinc method in floating-point arithmetic. There is no error bound. The value is judged by two tests:

1. two grids with different steps and ranges agree to 1e-10;
2. for correlation −1/2 the program gives the exact value −1/3 to 1e-10.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 --with scipy==1.18.1 python -B corner_correlation.py`. The output must equal `corner_correlation.txt`.

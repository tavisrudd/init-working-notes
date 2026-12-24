# Computations for this chapter

No proof uses these numbers. Everything is floating-point arithmetic unless stated.

- `disc.py`: the curve of the noise-depth inequality and the area of the slice of the disc, compared on seven points. Output `disc.txt`.
- `filter_bounds.py`: least suprema of filters for 17 choices of T, g and C. `filter_certificates.txt` holds rational primal and dual solutions of the linear programmes. `check` verifies them. The signs, sums and moments are rational, with powers rounded to 30 digits, and the supremum over the interval is bounded by the values at Chebyshev points. It then compares with the noise-depth inequality. Output `filter_bounds.txt`.
- `irreversible.py`: the two chains without reversibility. It prints the norms on mean-zero functions, the difference of the targets, and compares the laws of the paths in exact arithmetic for T up to 10. The infinite chain is cut off at age 40 T. Output `irreversible.txt`.
- `short_chains.py`: signed averages against burn-in on a 24-state chain, the guarantee for g = 0.05 and M = 10, one simulation with a fixed seed, the effect of a wrong gap, and the value of the lower bound for all estimators. It takes about 50 seconds. Output `short_chains.txt`.

Run in this directory:

    python3 disc.py
    python3 filter_bounds.py check filter_certificates.txt
    uv run --no-project --with numpy==2.5.5 python irreversible.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python short_chains.py 1

Each output must equal the stored file. The certificates were made with `filter_bounds.py solve`, which needs numpy and scipy.

# Computation for this chapter

No proof uses a computation. The programs here test the theorems and supply the simulated numbers in the introduction, in Table 1, in Section 6 on draws and in Section 8 on samples near a corner.

| Stored output                                                                                        | Made by                                                                     | Check                              |
|------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------|------------------------------------|
| `runs/path-one-120.txt`, `runs/path-one-500.txt`, `runs/path-half-120.txt`, `runs/path-half-500.txt` | `bash run.sh one-120`, and so on; 15 to 65 seconds each                     | `python3 -B check_runs.py paths`   |
| `runs/corners.txt`                                                                                   | `bash run.sh corners`, about 20 seconds                                     | `python3 -B check_runs.py corners` |
| `runs/draws.txt`                                                                                     | `uv run --no-project --with numpy==2.2.6 python draws.py`, about 30 seconds | `python3 -B draws.py --check`      |

`python3 -B check_runs.py formulas` compares four forms of the rate at a corner with two exponents for five pairs of exponents: a double integral by quadrature, the ratio of Beta functions, the form with hidden weights, and Selberg's integral. It also checks the factor 4 for an unknown multiplicity. Each check takes less than a second and needs only the standard library of Python. The simulations in Rust need a compiler and no packages, and `draws.py` needs NumPy. All seeds are fixed.

`onepath.rs` simulates one path of the race for the loss (x1 x2)^q on the unit square with density 1 + x1. The learning coefficient is 1/q and the multiplicity is 2. "one" and "half" in the names of the outputs are the values of the learning coefficient, and 120 and 500 are the values of log t. Each output rests on 20000 paths. It has the number of changes, the score |W| - nu(D) with its variance, the error of the integral of the energies, and the estimates of the multiplicity and of the learning coefficient. "With the cut" is the limiting variance divided by (1 - T^(-1/2))^3, T = log t, because the estimate uses only energies below exp(-sqrt T).

`corner.rs` simulates samples near a corner with up to 10^12 points, of which only those without a point below them in both coordinates are generated. For up to 1000 points it compares this shortcut with a full sample. It also simulates the process with three exponents 1, 1, 1 and speeds 0, 1, 2.5. The example with logarithmic factors shows a slow approach to the limit.

`draws.py` compares three estimates of the exponent from the same draws of the reference law, for exponent 1 and the multiplicities 1 and 2: the fit to one path, the counts at two levels with k = floor((log N)^(5/2)), and the zero of the polynomial in the counts with k = floor(1.5 N^(2/3)). The multiplicity is known to all three. Its check asks only that both direct estimates have a smaller median error than the path in every line.

A simulation has no certificate. The checks read the stored outputs and ask whether they agree with the formulas within 4.5 standard errors, or, where the theorem is a limit, within a stated distance.

`runs/RUNS.json` has the commands, times and SHA-256 hashes of programs and outputs.

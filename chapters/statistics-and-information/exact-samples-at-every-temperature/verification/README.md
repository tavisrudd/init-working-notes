# Computation for this chapter

One proof uses a computation: the acceptance bound 0.55 for the circle, and the algebraic identities and ranges of both atlases are checked as well. The program is `check_atlas.py`. It works in ball arithmetic (python-flint) and with exact algebra (sympy), and draws no random numbers. It takes a few seconds:

    uv run --no-project --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath==1.3.0 python check_atlas.py atlas

The output must equal `runs/atlas.txt`. The last line is `19 of 19 tests passed`.

All other numbers are floating-point results of simulations, with fixed seeds, and no proof uses them. `sampler.rs` contains the samplers and `run.sh` builds it with `rustc` and sets all seeds and sample sizes. `check_curve.py` and `check_geodesic.py` are separate small simulations. The other stored outputs are checked without a new simulation:

| Stored output       | Made by                | Check                                                                                                         |
|---------------------|------------------------|---------------------------------------------------------------------------------------------------------------|
| `runs/evidence.txt` | `bash run.sh evidence` | `check_atlas.py evidence runs/evidence.txt`: envelope masses again, Z(n) enclosed (circle) or by quadrature without error bound (regression) |
| `runs/path.txt`     | `bash run.sh path`     | `check_atlas.py path runs/path.txt`: number of changes against the limit, Z(n) for the circle                  |
| `runs/data.txt`     | `bash run.sh data`     | `check_sim.py data runs/data.txt runs/reweight.txt`: a second estimate from samples without data              |
| `runs/reweight.txt` | `bash run.sh reweight` | the second estimate                                                                                           |
| `runs/curve.txt`    | `python3 check_curve.py` | the program itself, about ten seconds, fixed seed: changes for shifted logistic densities, largest error of the evidence curve, changes per unit of Fisher length |
| `runs/geodesic.txt` | `python3 check_geodesic.py` | the program itself, about two seconds, fixed seed: mean number of changes and of draws on the path between two laws |
| `runs/rates.txt`    | `bash run.sh rates`    | `check_sim.py rates runs/rates.txt`: closed form at n = 0, and the lower bound for the acceptance             |

The outputs for one model in `runs/evidence.txt` share a seed, so their deviations are correlated. The five matrices S in `run.sh` were chosen by hand. The second estimate for the regression with data uses the same sampler without the data term, so it is not independent of the program.

`runs/RUNS.json` has the commands, times and SHA-256 hashes of programs and outputs.

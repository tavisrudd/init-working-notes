# Computation for this chapter

The numbers in the section on computed values are floating-point values without error bounds. No proof uses them.

Check the stored outputs (a few seconds, no simulation):

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python check_outputs.py

The output must equal `check_outputs.txt`. The check recomputes the second moments, the hitting probabilities and the shares by the adjoint recursion on another grid. For the pilots in model B(3.5) at n = 10^10 it bounds the failure probability from below without simulation. The counts of the other simulations have no certificate; the check compares them with the stored outputs.

Three more programs use no random numbers. Each takes a few seconds, and its output must equal the stored file:

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python adapted_ladders.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python check_bounds.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python longer_runs.py

`adapted_ladders.py` computes the table for unequal ladders and run times. `longer_runs.py` computes the table for runs of length s/n_j in models C and R. It uses other cells and other fluxes than `annealing_weights.py`, and it checks the conservation of mass. `check_bounds.py` tests inequalities from the proofs for the adapted ladder and the reversed process on examples.

| Stored output                          | Command                                                                  | Seeds             |
|----------------------------------------|--------------------------------------------------------------------------|-------------------|
| `annealing_weights.txt`                | `python annealing_weights.py`                                            | 1, 2, 3 (inside)  |
| `random-walk-b35-n1e10-groups32.txt`   | `python pilots_random_walk.py B3.5 rwm 1 1e10 1 3 14400 46 32 9 12`      | 46                |
| `random-walk-b2-n1e8-groups32.txt`     | `python pilots_random_walk.py B2 rwm 1 1e8 1 3 28800 44 32 9 12`         | 44                |
| `random-walk-b35-n1e10-groups1024.txt` | `python pilots_random_walk.py B3.5 rwm 1 1e10 1 3 36864 47 1024 9 12`    | 47                |
| `adapted_ladders.txt`                  | `python adapted_ladders.py`                                              | none              |
| `check_bounds.txt`                     | `python check_bounds.py`                                                 | none              |
| `longer_runs.txt`                      | `python longer_runs.py`                                                  | none              |

`runs/RUNS.json` has the commands and the SHA-256 hashes of programs and outputs. `annealing_weights.py` uses the Langevin diffusion on a grid with backward Euler steps. `pilots_random_walk.py` uses a random walk with Metropolis acceptance on the continuous circle, a local substitute. Model S of the text is called A in `annealing_weights.py`, `check_outputs.py` and `pilots_random_walk.py`, and `sin^2` in `adapted_ladders.py`. The region A of the text is called T in the first three. The first lines of each program describe the models and the method.

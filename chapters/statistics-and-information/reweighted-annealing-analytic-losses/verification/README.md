# Computation for this chapter

The numbers in the section on computed values are floating-point values without error bounds. No proof uses them.

Check the stored outputs (a few seconds, no simulation):

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python check_outputs.py

The output must equal `check_outputs.txt`. The check recomputes the second moments, the hitting probabilities and the shares by the adjoint recursion on another grid. For the pilots in model B(3.5) at n = 10^10 it bounds the failure probability from below without simulation. The counts of the other simulations have no certificate; the check compares them with the stored outputs.

| Stored output                          | Command                                                                  | Seeds             |
|----------------------------------------|--------------------------------------------------------------------------|-------------------|
| `annealing_weights.txt`                | `python annealing_weights.py`                                            | 1, 2, 3 (inside)  |
| `random-walk-b35-n1e10-groups32.txt`   | `python pilots_random_walk.py B3.5 rwm 1 1e10 1 3 14400 46 32 9 12`      | 46                |
| `random-walk-b2-n1e8-groups32.txt`     | `python pilots_random_walk.py B2 rwm 1 1e8 1 3 28800 44 32 9 12`         | 44                |
| `random-walk-b35-n1e10-groups1024.txt` | `python pilots_random_walk.py B3.5 rwm 1 1e10 1 3 36864 47 1024 9 12`    | 47                |

`runs/RUNS.json` has the commands and the SHA-256 hashes of programs and outputs. `annealing_weights.py` uses the Langevin diffusion on a grid with backward Euler steps. `pilots_random_walk.py` uses a random walk with Metropolis acceptance on the continuous circle, a local substitute. Model S of the text is called A in the programs, and the region A of the text is called T. The first lines of each program describe the models and the method.

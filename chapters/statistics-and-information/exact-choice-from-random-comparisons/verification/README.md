# Small cases and simulations

`check_exact.py` enumerates in rational arithmetic all fillings of finite stacks for graphs with three and four items. The output law of a round that succeeds is exactly the target, for estimates far from it, also given each possible number of samples in the round. It also checks the sampler that takes one sample on each edge of a tree.

`check_steps.py` checks in rational arithmetic the potential for two copies in the proof on the truncated estimate, and in floating point the descent that computes the estimate.

`check_lemmas.py` checks in floating point the identity and the bound for the edge sums, the values for grids quoted in the text, and the information bound for a path with two modes.

`path_exact.py` solves the linear equations for Algorithm 1 on the path with two modes.

`check_table.py` builds the table of measured numbers from the stored runs `runs.txt` and tests the output laws. `runs_exactness.txt` holds four larger runs for small instances. The simulations have no certificate.

No proof uses these numbers. Commands, a few seconds each:

- `python3 check_exact.py`, `python3 check_steps.py`, `python3 check_table.py` (standard library)
- `uv run --no-project --with numpy==2.5.5 python check_lemmas.py`
- `uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python path_exact.py`

Each output must equal the file of the same name with the ending `.txt`.

To repeat the simulations, which takes a few minutes on twelve cores: in an empty directory `W` with a subdirectory `inst`, run `python instances.py W/inst > instances.txt` (needs numpy), `rustc -O -o W/sampler sampler.rs`, and `bash run_all.sh W > runs.txt`. The seeds are in the scripts.

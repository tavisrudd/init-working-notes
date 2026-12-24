# Checks

`verify.py` checks in exact integers and rationals: the 13 and 49 pairs of the example with three voters; the identity for tournaments with four vertices; the cube of covariances with its bounds, the culture on six rankings and the action of a relabelling; the relations of the conference matrix, the icosahedron and the orbits; the means over the even rankings of four to seven candidates; and the correlation identity for the Condorcet winner with four to six candidates. It encloses the two limits by interval arithmetic. For the strict local maximum it differentiates the limit exactly with sympy and certifies the signs of the five pivots by intervals.

`finite.rs` computes the table for finite electorates, odd n up to 61, in binary floating point. Its header gives the error bound: every printed number has absolute error below 1e-8, and the smallest gain for n from 3 to 61 is 0.0104. The output is `finite.txt`.

`check_finite.py` is a second program for the same table. It is exact for n up to 13 and in binary floating point up to 61.

What rests on these programs: the numerical enclosures in the theorem on the gap, but not its sign; the negative definite second derivative in the theorem on the local maximum; the range from 3 to 61 in the theorem on finite electorates; and the orbits in the theorem on the icosahedron. sympy is trusted for the differentiation.

Commands:

- `uv run --no-project --with sympy==1.14.0 --with mpmath==1.3.0 python verify.py` (three seconds); the output must equal `verify.txt`, in which every test line begins with True
- `uv run --no-project --with numpy==2.5.5 python check_finite.py` (twenty seconds, 300 MB); the output must equal `check_finite.txt`
- `rustc -O finite.rs -o BIN && BIN 61` (six minutes, 250 MB); the output must equal `finite.txt`

`runs/RUNS.json` holds the hashes.

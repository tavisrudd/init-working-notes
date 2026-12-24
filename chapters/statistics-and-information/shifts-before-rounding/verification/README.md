# Computations for this chapter

No theorem rests on these programs. Two remarks report numbers from them and say so.

- `exact_checks.py`: rational arithmetic. Errors are computed from the definition, by integrating over the position piece by piece, and compared with the closed forms: every joint law, the transport identity with wrapping, the stock, equally spaced shifts, worst positions, the noise for which equal spacing is not best, and the distinct differences in the proof for unknown shifts. The laws are random with a fixed seed, for the values of n that are printed. Output `exact_checks.txt`.
- `ten_readings.py`: floating point. The cosine law with the arcsine estimate, and the table for ten readings with normal noise. The Fourier sums stop at 20000 terms. Output `ten_readings.txt`.
- `hexagon.py`: floating point, fast Fourier transform on grids of 240, 480 and 960 points a side. For each n it finds the best uniform law on a shrunken hexagonal cell, for widths from 0.3 to 1 on a grid of step 0.005, and evaluates an explicit law with a smaller error. There is no rigorous enclosure. It takes about 40 seconds. Output `hexagon.txt`.

Run in this directory:

    python3 exact_checks.py
    python3 ten_readings.py
    uv run --no-project --with numpy==2.5.5 python hexagon.py

Each output must equal the stored file.

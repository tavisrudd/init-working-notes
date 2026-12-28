# Checking the bounds in The Price of Global Positivity

Run the following commands in this directory with Python 3 and a C++17
compiler named `g++` with unsigned 128-bit integers. Keep Python assertions
enabled. Python 3.13.18 and GCC 15.3.0 were used for the checks. The
programs are deterministic and use only standard libraries.

```bash
set -eo pipefail
sha256sum -c SHA256SUMS
python3 circle.py | cmp - circle.txt
python3 check.py | cmp - gaussian.txt
```

The first program checks the proposition on planar amplification. It uses
the 800 heights in `circle_profile.txt`, tests the odd cycle bound and
checks the interpolation inequalities over the whole semicircle.

The second checks the proposition on the universal price. It reads
the 200 knots in `profile_hex.txt` as exact dyadic numbers. It tests
60 leading minors for the single correlation bound. The trial profile
check compiles `sum.cpp` in a temporary directory, bounds the moments and
checks the Gaussian overlap on 392 intervals. The proof gives the tail
and interpolation estimates connecting these tests to all correlations.

The bounds rely on the mathematical reductions in the chapter and on
correct execution of the Python and C++ integer arithmetic. The output
files record the expected standard output. The checksum list covers the
programs, inputs and both output files.

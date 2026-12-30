"""Replay the six torus counts at 13 and check the local polynomial tests."""

import argparse
from itertools import product
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
P = 13
MASSES = (1, 2, 4, 8, 16)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def count():
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "replay13"
        subprocess.run(["rustc", "--edition=2021", "-O", "-C", "overflow-checks=yes",
                        HERE / "replay13.rs", "-o", binary], check=True)
        return subprocess.check_output([binary]).decode("ascii").splitlines()


def direct():
    # Eliminate the sixth coordinate, then fix the fifth to one.
    return sum((sum(xs) + 1) * (sum(m*m * pow(x, -1, P)
                for m, x in zip(MASSES, xs)) + MASSES[-1]**2) % P == 8
               for xs in product(range(1, P), repeat=4))


def verify(rows):
    labels = [m*m for m in MASSES] + [8]
    require(sorted(10*a % P for a in labels) == [1, 2, 3, 4, 10, 12], "labels")
    require(len(rows) == 6, "expected six counts")
    traces = []
    for j, row in enumerate(rows, 1):
        q, n, t = map(int, row.split()[1::2])
        require(row == f"q {P**j} N {n} t {t}" and n >= 0, "count format")
        require(t == q**3 - 5*q*q + 5*q - 19 - n, "trace")
        if j == 1:
            require(n == direct(), "base-field enumeration")
        traces.append(t)

    # P(X) = sum c[i] X^(12-i). Newton identities and reciprocity.
    c = [1]
    for j in range(1, 7):
        coefficient, remainder = divmod(-sum(t*c[j-i] for i, t in
                                              enumerate(traces[:j], 1)), j)
        require(remainder == 0, "Newton identity")
        c.append(coefficient)
    c.extend(P**(3*(6-i)) * c[i] for i in range(5, -1, -1))
    require([v % P for v in c] == [1, 7] + [0]*11, "unit root reduction")

    # Twice the valuation above the supporting line of P(1+Y).
    b = [sum(comb(12-i, j)*c[i] for i in range(13-j)) for j in range(13)]
    excess = [2*((v & -v).bit_length()-1) + j - 12 for j, v in enumerate(b) if v]
    require(len(excess) == 13 and min(excess) == 0, "Newton polygon")
    require([j for j, e in enumerate(excess) if e == 0] == [0, 4, 12], "face")
    require(1 not in excess, "no half-step term")
    require(excess[7] == 3, "seventh term")
    # For Y^2 = 2Z write P(1+Y)/64 = U^2 + 2E + 2Y O, U = 1+Z+Z^3.
    # Arrays are in ascending order. Compute E and O modulo two.
    even = [b[2*i] // 2**(6-i) for i in range(7)]
    odd = [b[2*i+1] // 2**(6-i) for i in range(6)]
    square = [1, 2, 1, 2, 2, 0, 1]
    e = [((a-u)//2) % 2 for a, u in zip(even, square)]
    o = [(a//2) % 2 for a in odd]

    # Binary polynomials encoded by coefficient bits. For Q = Z + Z^2,
    # E - Z Q^2 = (1+Z) U and (1+Z) Q - O = Z^2 modulo U over F_2.
    U, Q = 0b1011, 0b110
    E = sum(a << i for i, a in enumerate(e))
    O = sum(a << i for i, a in enumerate(o))
    require(E ^ (Q << 2) ^ (Q << 3) == U ^ (U << 1), "first correction")
    require(Q ^ (Q << 1) ^ O == 4 ^ U ^ (U << 2), "second correction")
    require(all((z**3 + z + 1) % 2 for z in (0, 1)), "cubic over F_2")
    lines = rows + ["c " + " ".join(map(str, c)),
                    "b mod 256 " + " ".join(str(v % 256) for v in b),
                    "P mod 13 = X^11 (X + 7)",
                    "face 0 4 12   cubic Z^3 + Z + 1 rootless mod 2",
                    "E mod 2 " + " ".join(map(str, e)),
                    "O mod 2 " + " ".join(map(str, o)),
                    "E - Z Q^2 = (1+Z) U mod 2",
                    "(1+Z) Q - O = Z^2 mod (2,U)"]
    return ("\n".join(lines) + "\n").encode("ascii")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="use the saved six counts")
    mode.add_argument("--generate", action="store_true", help="print a new certificate")
    args = parser.parse_args()
    expected = HERE / "thirteen.txt"
    data = verify(expected.read_text("ascii").splitlines()[:6] if args.check else count())
    if not args.generate:
        require(data == expected.read_bytes(), "certificate mismatch")
    sys.stdout.buffer.write(data)

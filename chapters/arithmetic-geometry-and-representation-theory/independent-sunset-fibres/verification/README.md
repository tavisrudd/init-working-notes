# The six counts at 13

The evidence identifier is `thirteen`. From this directory run

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

Use Python 3.8 or newer, Rust 1.67 or newer and a linker. The replay uses
only the standard libraries. On a 64-bit Linux host with Python 3.13.18
and rustc 1.100.0 it takes about seven seconds under a 600 MiB limit.
The executable lives in a temporary directory. The command must exit
successfully and reproduce `thirteen.txt` byte for byte.

## Count

For each $q=13^k$, $1\le k\le6$, count projective solutions with all
coordinates nonzero to $\sum x_i=\sum a_i/x_i=0$. Scaling the list
$(1,4,16,64,256,8)$ by 10 and sorting modulo 13 gives
$(1,2,3,4,10,12)$. The same list works for 21 in place of 8.

The digits of a field element in base 13 are its coefficients in
ascending powers of $Z$. For $k$ in order, use $Z^k=h(Z)$, where the
digits of 2, 24, 32, 201, 32, 193 give the respective polynomials $h$.
The powers of $Z$ must run once through all nonzero elements and return
to 1. This checks the field and the inverse table.

Write $d$ for the constant digit. The arrays in `replay13.rs` count the
values of $-d(1/x)-b\cdot x$ over nonzero $x$, with the dot product on
digits. One pass per digit adds its contribution for every frequency $b$.
Cyclic convolution at the six frequencies $a_i b$ multiplies the
character sums. Subtracting a constant from every bin preserves the
value at a primitive thirteenth root.

For each nonzero frequency line take the representatives with first
nonzero digit 1 and 2. Conjugation by a nonzero scalar $c$ replaces
$b$ by $c^2 b$ after changing variables. Thus these two representatives
and all twelve conjugates cover each frequency twice. If $H$ is the sum
of the product histograms, their contribution is
$(12H_0-\sum_{i>0} H_i)/2$. Add $(q-1)^5+2$ for the origin and axes
and divide by $q^2$, as in the chapter. The program checks exact
division. Partial histograms have at most $q-1$ entries counted with
multiplicity. The convolutions use signed 128-bit integers. Overflow
checks remain enabled throughout.

## Polynomial checks

The first six lines record $q$, the count $N$ and the trace
$t=q^3-5q^2+5q-19-N$. The checker also enumerates the $12^4$ choices
at $q=13$ after eliminating the sixth coordinate and fixing the fifth
to 1. Newton identities and reciprocity with multiplier $13^3$ give
the coefficients of $P(X)$ in descending order. The row for $P(1+Y)$
gives residues in ascending order modulo 256.

For $Y^2=2Z$, put $U=1+Z+Z^3$ and $Q=Z+Z^2$. The last four lines
give the ascending coefficients of $E,O$ modulo two in
$P(1+Y)/64=U^2+2E+2YO$ and the two identities used to square
$U+YQ$. The checker also tests the Newton polygon, the cubic over
the two-element field and the reduction of $P$ modulo 13.

The full replay trusts the Rust enumeration and Python arithmetic.
`python3 verify.py --check` skips Rust, assumes the six saved counts and
checks the base-field count and all subsequent arithmetic.
`python3 verify.py --generate` prints a fresh result without comparing
it to the file. The geometric trace formula and the deduction of
irreducibility for all powers belong to the chapter.

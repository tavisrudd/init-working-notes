# The octahedron example

`octahedron.py` checks the inequalities of the example on the octahedron in exact rational arithmetic. It computes the trace of the inverse kernel matrix in two ways, by elimination and from the characteristic polynomial, and compares the octahedron with the closed form of its spectrum. It uses only the Python standard library.

Run `python3 octahedron.py` in this directory. The output must equal `octahedron.txt`. The script stops with an error if an inequality fails.

The script certifies one kernel and one competitor. The theorems of the chapter are proved in the text and do not use it.

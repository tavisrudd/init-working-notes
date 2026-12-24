# Functions of few linear forms on small spaces

`check_forms.py` tests the theorem and the proposition of the chapter on complete lists of functions. It computes the periods of a function on every subspace straight from the definition. It uses exact arithmetic and the Python standard library only. No proof depends on it.

- All functions on F_2^2, F_2^3 and F_3^2 up to renaming the values, which covers every set S at once, and all functions with two values and f(0) = 0 on F_2^4 and F_4^2. For every l below the dimension: if the function depends on at most l linear forms on each subspace of dimension l+1, it does so on the whole space. For l = dim V - 2 the periods must contain a plane. For each l some function in the list depends on more than l linear forms, so dimension l does not suffice.
- F_3^3 with three values, F_4^3 with two and F_2^5 with three: the functions with f(0) = 0 that depend on at most one linear form on each plane are built plane by plane. Their number must be the number of functions of one linear form.

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_forms.py     # check_forms.txt

`runs/RUNS.json` holds the hashes.

# Two tests of machines with a hidden sign

No proof of the chapter uses these programs.

- `single_steps.py`: the ring of three places of the first example. The law of two successive places is met exactly, in fractions, for flip parameters 1, 1/10, 1/100, 1/1000. The closed formula for the rate, the value for a sign that is even, and the bound for films are compared with sums over all steps and over all words of up to ten letters, in floating point.
- `longer_words.py`: two random laws, one of words of four letters over two letters, one of words of three letters over three letters in which three words are missing. The law of the words is met within 1e-11, and the bound for the rate falls in proportion to the flip parameter. Floating point.

Run each with `uv run -q --no-project --with numpy python -B NAME.py`, a few seconds. The output must equal `NAME.txt`. The assertions in the programs are the check.

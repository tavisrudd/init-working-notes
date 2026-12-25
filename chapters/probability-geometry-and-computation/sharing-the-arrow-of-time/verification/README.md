# Small cases: coalitions of observers and the arrow of time

No proof uses these programs. The two word probabilities in the remark on the noisy XOR come from part 4 of `coalitions.py`.

`coalitions.py`, in exact fractions:

1. The chain with four states of the introduction.
2. The theorem on fair coin tosses, for two and three observers and every family it covers.
3. The bit that sees the arrow of time next to a fair coin: the two word probabilities of the lemma.
4. The noisy XOR of Lynn, Holmes, Bialek and Schwab, from equations (E1) to (E3) of arXiv:2203.01916, for one choice of the two rates.
5. The example with nine states.
6. The chains with the least number of states for two, three and four observers. For three and four yes/no observers, no smaller set of points carries a flow that every deletion of one observer hides (rank modulo a prime; full rank modulo a prime implies full rank).

`four_states.py`, in exact fractions: three yes/no observers of a chain with four states, and the three questions about a chain with three states.

Records are tested for all words up to the length that is printed or written in the program. The theorems cover all lengths.

Python standard library, about two seconds:

    python3 -B coalitions.py
    python3 -B four_states.py

The outputs must equal `coalitions.txt` and `four_states.txt`. With `--check FILE` a program recomputes and compares.

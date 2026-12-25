# Small cases: yes/no questions and the arrow of time

`yes_no_questions.py` tests small cases of the chapter. No proof uses it.

1. Two tosses of a biased coin and two rolls of a die with three sides: for every yes/no question each word of answers is as likely as its reversal. Three answers about two tosses show time.
2. Three tosses of a fair coin: the two probabilities 6/64 and 5/64 of the introduction.
3. The steps 1, 2, 4 on Z/7 and the uniform ring with four places: no yes/no question shows time.
4. The ring with six places and six different probabilities: the word 0011 is shown from one place only, and the relative entropy of the record stays within a bounded distance of that of the chain.
5. Rings with an even number of places from 6 to 60: the two lemmas behind the theorem on even rings.

Probabilities are exact fractions. The relative entropies in part 4 are floating point, printed to three decimals. The words are tested up to the length that is printed. Equality for words of length 2n-1 decides equality of the records of a chain with n states, so the tests for the coin and for the ring with four places are complete. The tests for the die and for Z/7 stop earlier, and there the theorem covers the rest.

Run `python3 -B yes_no_questions.py` (Python standard library, a few seconds). The output must equal `yes_no_questions.txt`. With `--check yes_no_questions.txt` the program recomputes and compares.

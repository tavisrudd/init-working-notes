# Exact replay for "How Long Can Two People Disagree?"

Python 3.10 or later, standard library, exact arithmetic (integers, fractions, and two number fields given by irreducible polynomials). Run `python3 -B dialogues.py`. It must print `dialogues.txt`, in well under a minute.

The function `replay` carries out a dialogue from its data: weights, event, partitions, true state, first speaker. It knows nothing about the constructions. The program

- replays the dialogue on five states of the introduction;
- replays the examples of length n - 2 and ceil(n/2), and the example of 1982 on k^2 equally likely states with added states, for all n from 4 to 40;
- replays the example with two actions for n from 2 to 30;
- replays the ten states with ratio (1 + sqrt 17)/4 in the field of sqrt 17;
- checks the odds of all cells in the table of 32 states and replays the dialogue;
- replays the examples with ratio two, and those with only direct announcements;
- searches all events, pairs of partitions, first speakers and true states, for n equally likely states (n from 2 to 7, posteriors and two actions), for four states with integer weights at most 5, and for five states with integer weights at most 4. States of equal weight are interchangeable, so one event and one first partition is taken from each orbit.

The searches have no certificate: they are complete enumerations. In the chapter they are used only for the values 2, 3, 3, 4 with two actions and equally likely states. The table of 32 states is a certificate, and the program checks it.

`runs/RUNS.json` has the hashes; the check there runs the program and compares its output.

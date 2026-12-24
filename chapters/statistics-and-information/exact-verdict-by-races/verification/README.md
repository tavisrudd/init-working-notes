# Small exact cases

`check_walk.py` checks statements of the chapter in small cases: the mean, the output and the independence of time and output for the walk; the mean under the predictive law, with prior weights, and for merging; a sampler for three hypotheses; the mean of the arranged walk quoted in the text (binary observations, 0.99 against 0.01, N up to 12); the numbers of draws for binary data; and the balanced order on random data. Checks 1 to 5 use rational arithmetic, check 6 uses floating point for the exponential function. No proof in the chapter uses these numbers. The numbers in the text after the theorem on the arranged walk come from check 4.

`check_adaptive.py` evaluates, in floating point, the mean number of races of the walk with adaptive pilot for symmetric binary observations. It supports the remark that this method costs more than the walk in the given order in all cases computed.

Run `python3 check_walk.py` and `python3 check_adaptive.py` (standard library only, seconds). The outputs must equal `check_walk.txt` and `check_adaptive.txt`. `runs/RUNS.json` holds the hashes.

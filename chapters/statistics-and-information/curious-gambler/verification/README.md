# Numbers that are not proved

`constants.py` computes, in floating point and without error bounds, the numbers of two remarks.

- `theta_*`: the solution of θ = (1 − θ)^(2γ − 1), γ Euler's constant, where the two terms in the corollary "Two ways to lose a coin" are equal.
- `b_*`: the solution of b/2 = ϱ(b) in the theorem "The best fixed bankroll", from the law of the first passage time of Brownian motion with drift.
- For the horizons N = 1600 and N = 6400: the worst expected regret of one bankroll m, from the exact law of the leaving time, and a lower bound for the worst expected regret of every policy that knows N. The lower bound is the least average regret over two coins, 1/2 − 1.259/√N with weight 0.602 and 1/2 + 0.828/√N with weight 0.398, computed by backward induction. Any two coins and weights give a lower bound.

Run `uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python -B constants.py`. The output must equal `constants.txt`. It takes a few seconds. No theorem of the chapter uses these numbers.

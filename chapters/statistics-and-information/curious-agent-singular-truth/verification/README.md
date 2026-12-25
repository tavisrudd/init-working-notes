# Numbers that are not proved

`spending.py` computes, in floating point and without proved error bounds, the decimal numbers of the chapter.

- The table of examples: for the mean parameters a³, a² and b² − a³ and for a prior density a², the learning coefficient λ, the value V(0), the least and the largest value of V on [−9, 9], and ν, the mean of V at a standard normal point. The program also prints the mean of b², which equals 2λ by a proposition of the chapter. For a² the infimum of V is 0, which is not reached on the grid.
- The points of the three curves in the figure.
- For a³ a lower and an upper value for the mean of the limit law. The Brownian motion is followed over short intervals of time, on which the region where the agent stays is replaced by a smaller or a larger one with straight sides. For these the crossing probabilities of a Brownian bridge are known exactly. Rounding, the quadrature in space and the deviation of the region from the straight sides between 41 points are not bounded.

Run `uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python -B spending.py`. The output must equal `spending.txt`. It takes less than a minute. No theorem of the chapter uses these numbers.

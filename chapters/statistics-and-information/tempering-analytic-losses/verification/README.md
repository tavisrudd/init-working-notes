# Computation for this chapter

`tempering_times.py` computes the numbers in the tables of the introduction, of the section on six spins and of the last section, in floating-point arithmetic and without error bounds. No proof uses them.

It treats the loss sin(a)^6 sin(b)^2 on a product of two spheres, reduced to the two polar angles, and the losses sin(t/2)^2 and sin(t)^2 on the circle, with ladders 1, 2, 4, ..., 2^J.
For each it prints relaxation times: of the Langevin diffusion at the last level, of the tempering chain, of the diffusion for the average law, of the target with the mobility of the average law, and of the tempering chain on the upper half of the ladder.
For the circle with two wells it also prints the time and the stationary probability of the target level when the learning coefficient used for the level weights is wrong by a given amount.

For six XY spins it prints a lower bound for the relaxation time of the Langevin diffusion, from functions of the angle between the first two spins, its local exponent, the probability that these spins are far from collinear, and n times the mean energy.

For the circle with two wells it prints the asymptotic variance of time averages at the target level, for the sign of the well and for the energy.

Run

    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python tempering_times.py

It takes about 40 seconds and less than 600 MB. The output must equal `tempering_times.txt`. The first lines of the program describe the models, the grids and the method. The start vector is seeded.

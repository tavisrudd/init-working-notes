# Checks for three places of the chapter

- `two_sensors.py` checks the numbers in the proposition "Speed must be counted in total", for noise 1/1000 and 1/40. It verifies in rational arithmetic, with the Python standard library, that a stated covariance matrix is the stationary covariance of the signal and the two sensors, and computes L = exp(2I) - 1 and the entropy flow from it. Run `python3 two_sensors.py`. The output must equal `two_sensors.txt`.
- `holding_exact.py` tests the formulas of the section "Holding the signal" for linear pairs in rational arithmetic, and the number 67/16 in the remark on stiffness. Run `python3 -B holding_exact.py`. The output must equal `holding_exact.txt`.
- `holding_angle.py` tests the pair with an angle in the same section, in floating point. Run `uv run -q --no-project --with numpy python -B holding_angle.py`, a few seconds. The output must equal `holding_angle.txt`.

No other statement of the chapter uses a computation. The proofs of the section "Holding the signal" do not use the last two programs.

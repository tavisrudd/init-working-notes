# Two sensors that beat the largest response rate

`two_sensors.py` checks the numbers in the proposition "Speed must be counted in total", for noise 1/1000 and 1/40. It verifies in rational arithmetic, with the Python standard library, that a stated covariance matrix is the stationary covariance of the signal and the two sensors, and computes L = exp(2I) - 1 and the entropy flow from it.

Run `python3 two_sensors.py`. The output must equal `two_sensors.txt`. No other statement of the chapter uses a computation.

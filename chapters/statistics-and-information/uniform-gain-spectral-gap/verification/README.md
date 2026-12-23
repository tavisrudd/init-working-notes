# Gains of six estimators of a precision matrix

`gains.py` simulates the gains of the rules in the chapter for p = 3 and 5 degrees of freedom, with real and complex data and two covariance matrices. It compares each with the mean of the formula in the chapter over the same draws. It uses floating-point arithmetic, a fixed seed and NumPy.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python gains.py`. The output must equal `gains.txt`. The table in the chapter copies the real case. No proof uses these numbers.

For complex data the rules with poles have a loss of infinite variance, and so does their formula. Their standard errors are only indicative.

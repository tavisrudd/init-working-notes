# Prices for four bits on a line

The table of the chapter has the prices of joint laws of four bits at the places 0, 1, 2, 3 of a line, in two orders. `enclose.py` encloses them.

- The law p\* of largest entropy, and the law p\* − x₁x₂x₃/3200, have rational probabilities. The program checks exactly that they have the same pair laws and that the second is positive. Their prices are sums of rational multiples of logarithms of rationals. Each logarithm is enclosed between two rational numbers, and the resulting intervals have a width below 10⁻²⁸.
- For the order 1, 2, 3, 4 the least price is enclosed. The upper end is the price of a rational joint law with the given pair laws. The lower end is a lower bound, valid for all such laws, for a tangent plane of the price, which is a convex function. The search for that law uses floating point and does not have to be trusted.
- For the order 1, 4, 2, 3 the least price is that of p\*, by the theorem on four sites.

Run `python3 -B enclose.py`, with Python 3.9 or later and the standard library only. The output must equal `enclose.txt`. It takes less than a second. The theorems do not use these numbers, and that p\* is not cheapest in the order 1, 2, 3, 4 is proved in the text by hand.

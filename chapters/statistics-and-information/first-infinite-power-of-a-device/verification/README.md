# Exact checks of the explicit devices

Every statement of the chapter is proved in its text. `check_devices.py` tests the explicit matrices in rational arithmetic, with √6 adjoined where one vector needs it. It searches nothing.

- The device of the theorem on the first infinite power, for m = 2 and 3: one copy has the quotient 1 + 1/d at a witness, and m copies have a common zero. That m - 1 copies have none is proved by hand for all m and is not tested.
- The device on 3×3 matrices: its Kraus form, the quotient 2 at a witness, the identity behind the upper bound, and a common zero for two copies.
- The devices near validity, n = 3 to 12: the value 1 + 15/(2n²+18n+3). For n = 3, 4, 5 also the full map, the quotient at a witness, and a common zero for two copies.
- The device on 3×3 matrices with A ≤ 7/2 < 4 = L: the matrices W that prove the two upper bounds and the matrices that prove L ≥ 4.
- The devices in even dimension, d = 2 and 4: the Kraus form, the quotients for one and two copies of a product vector, and a common zero beside a noiseless qubit.

Run in this directory:

    python3 -B check_devices.py --check

It uses the standard library only and takes about a second. The output must equal `check_devices.txt`, whose last line is `all checks passed`.

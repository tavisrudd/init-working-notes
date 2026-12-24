"""Check of runs/kernel-check-8-37.txt: the 72 forms left are exactly the 36 scalings of the form f = (1; 11, 15, 20, 21, 25, 28, 30, 34) and the 36 of its reversal.
Replay: python3 check_kernels.py"""
p = 37; top = (1, 11, 15, 20, 21, 25, 28, 30, 34); rev = (sum(top) % p,) + tuple(-x % p for x in top[1:])
orb = lambda f: {(s * f[0] % p,) + tuple(sorted(s * x % p for x in f[1:])) for s in range(1, p)}
L = [l.split() for l in open('runs/kernel-check-8-37.txt') if l[0] != '#']
got = {tuple(map(int, l[2:])) for l in L}
assert len(L) == len(got) == 72 and all(l[:2] == ['47376', '9'] for l in L) and got == orb(top) | orb(rev)
print('72 forms left = both orbits of the top form and its reversal')

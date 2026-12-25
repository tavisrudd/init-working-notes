"""Exact check of the one-vertex inequality for h = 2,...,6. With n = h-1, L(j) = log2(h-j) and integers 0 <= i, j <= n,
  Phi(i,j) = n (i L(j) + j L(i)) + (i^2 + j^2) log2(h) / 2  <=  (3/2) n^2 log2(h),  with equality only at (n,0) and (0,n).
Equivalent inequality of integers, after doubling and exponentiating:
  (h-j)^(2 n i) (h-i)^(2 n j) h^(i^2+j^2) <= h^(3 n^2).      usage: check_vertex.py"""
for h in range(2, 7):
    n = h - 1
    equal = []
    for i in range(h):
        for j in range(h):
            left, right = (h - j) ** (2 * n * i) * (h - i) ** (2 * n * j) * h ** (i * i + j * j), h ** (3 * n * n)
            assert left <= right, (h, i, j)
            if left == right:
                equal.append((i, j))
    assert equal == [(0, n), (n, 0)]
    print(f'h={h}: verified, equality at {equal}')
print('one-vertex inequality verified')

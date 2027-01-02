// Each symbol has a substochastic transition matrix. Rows sum to eight
// when both symbols are included. The initial distribution is uniform.
pub type Vector = [u64; 4];
pub type Pair = [[[[u64; 2]; 2]; 2]; 2];
pub const CASES: [Pair; 3] = [
    [
        [[[5, 1], [0, 2]], [[1, 1], [2, 4]]],
        [[[2, 1], [1, 1]], [[4, 1], [1, 5]]],
    ],
    [
        [[[4, 1], [1, 2]], [[2, 1], [1, 4]]],
        [[[3, 1], [1, 2]], [[2, 2], [1, 4]]],
    ],
    [
        [[[6, 0], [1, 1]], [[1, 1], [0, 6]]],
        [[[1, 5], [2, 0]], [[0, 2], [5, 1]]],
    ],
];
#[inline]
pub fn extend<const REVERSE: bool>(p: &Pair, u: Vector, s: usize) -> Vector {
    let mut a = [0; 4];
    for i in 0..2 {
        let [[x, y], [z, t]] = p[i][s];
        let (b, c) = (u[2 * i], u[2 * i + 1]);
        if REVERSE {
            a[2 * i] = x * b + y * c;
            a[2 * i + 1] = z * b + t * c;
        } else {
            a[2 * i] = x * b + z * c;
            a[2 * i + 1] = y * b + t * c;
        }
    }
    a
}
pub fn full(p: &Pair, n: usize) -> u128 {
    assert!(n <= 20);
    fn visit(p: &Pair, u: Vector, n: usize) -> u128 {
        if n == 0 {
            return (u[0] + u[1]).min(u[2] + u[3]) as u128;
        }
        visit(p, extend::<false>(p, u, 0), n - 1) + visit(p, extend::<false>(p, u, 1), n - 1)
    }
    visit(p, [1; 4], n)
}
#[inline]
pub fn dot(x: Vector, y: Vector) -> u128 {
    let a = x[0] as u128 * y[0] as u128 + x[1] as u128 * y[1] as u128;
    let b = x[2] as u128 * y[2] as u128 + x[3] as u128 * y[3] as u128;
    a.min(b)
}
// Balanced enumeration with no pruning is a faster exact reference at
// moderate horizons. Use 64-bit arithmetic only inside the safe range.
pub fn brute(p: &Pair, n: usize) -> u128 {
    assert!(n <= 28);
    let left = vectors::<false>(p, n / 2);
    let right = vectors::<true>(p, n - n / 2);
    if n > 20 {
        let mut total = 0u128;
        for x in left {
            for &y in &right {
                total += dot(x, y)
            }
        }
        return total;
    }
    let mut total = 0;
    for x in left {
        for &y in &right {
            let a = x[0] * y[0] + x[1] * y[1];
            let b = x[2] * y[2] + x[3] * y[3];
            total += a.min(b)
        }
    }
    total as u128
}
pub fn vectors<const BACK: bool>(p: &Pair, n: usize) -> Vec<Vector> {
    assert!(n <= 19);
    let mut data = vec![[1; 4]; 1 << n];
    for level in 0..n {
        let len = 1 << level;
        for i in 0..len {
            let u = data[i];
            data[i] = extend::<BACK>(p, u, 0);
            data[i + len] = extend::<BACK>(p, u, 1);
        }
    }
    data
}

// M[k] = E |sum length_j exp(i theta_j)|^(2k), reduced modulo P.
pub const P: u64 = 998244353;
#[derive(Clone, Copy)]
pub struct Walk {
    pub copies: [usize; 3],
}
pub const WALKS: [Walk; 8] = [
    Walk { copies: [1, 1, 0] },
    Walk { copies: [2, 2, 0] },
    Walk { copies: [4, 4, 0] },
    Walk { copies: [8, 8, 0] },
    Walk {
        copies: [16, 16, 0],
    },
    Walk {
        copies: [50, 50, 0],
    },
    Walk { copies: [2, 2, 2] },
    Walk { copies: [4, 4, 4] },
];
impl Walk {
    pub fn size(self) -> usize {
        self.copies.iter().map(|x| x + 1).product()
    }
}
pub fn inverses(last: usize) -> Vec<u64> {
    assert!(last > 0 && last <= 100000);
    let mut inv = vec![0; last + 1];
    inv[1] = 1;
    for i in 2..=last {
        inv[i] = P - (P / i as u64) * inv[P as usize % i] % P
    }
    inv
}
// For each length l let y=sum l^(2k) t^k/(k!)² and z=t y'.
// Then t z' = l² t y. The state (a,b,c) counts factors changed to z.
// Descending order leaves the previous coefficient available below.
pub fn symmetric(w: Walk, out: &mut [u64], inv: &[u64], state: &mut [u64]) {
    let [x, y, z] = w.copies;
    assert!(x <= 50 && y <= 50 && z <= 50 && state.len() == w.size());
    let stride = (y + 1) * (z + 1);
    let width = z + 1;
    state.fill(0);
    state[0] = 1;
    out[0] = 1;
    let mut factorial = 1;
    for k in 1..out.len() {
        for a in (0..=x).rev() {
            for b in (0..=y).rev() {
                for c in (0..=z).rev() {
                    let i = a * stride + b * width + c;
                    let mut sum = 0;
                    if a < x {
                        sum += (x - a) as u64 * state[i + stride]
                    }
                    if b < y {
                        sum += (y - b) as u64 * state[i + width]
                    }
                    if c < z {
                        sum += (z - c) as u64 * state[i + 1]
                    }
                    if a > 0 {
                        sum += a as u64 * state[i - stride]
                    }
                    if b > 0 {
                        sum += (4 * b) as u64 * state[i - width]
                    }
                    if c > 0 {
                        sum += (9 * c) as u64 * state[i - 1]
                    }
                    state[i] = sum % P * inv[k] % P;
                }
            }
        }
        factorial = factorial * k as u64 % P;
        out[k] = state[0] * factorial % P * factorial % P;
    }
}
pub fn two(out: &mut [u64], inv: &[u64]) {
    out[0] = 1;
    out[1] = 5;
    for k in 2..out.len() {
        let t = k as u64;
        let a = (2 * t - 1) * 5 * out[k - 1] % P;
        let b = (t - 1) * 9 * out[k - 2] % P;
        out[k] = (P + a - b) * inv[k] % P;
    }
}
pub fn direct(w: Walk, out: &mut [u64], inv: &[u64]) {
    let mut y = vec![0; out.len()];
    out.fill(0);
    out[0] = 1;
    for (i, count) in w.copies.into_iter().enumerate() {
        y[0] = 1;
        for k in 1..out.len() {
            let v = inv[k] * (i + 1) as u64 % P;
            y[k] = y[k - 1] * v % P * v % P;
        }
        for _ in 0..count {
            for k in (1..out.len()).rev() {
                let mut v = 0;
                for j in 0..=k {
                    v += out[k - j] * y[j] % P;
                }
                out[k] = v % P;
            }
        }
    }
    let mut fact = 1;
    for (k, x) in out.iter_mut().enumerate().skip(1) {
        fact = fact * k as u64 % P;
        *x = *x * fact % P * fact % P;
    }
}
pub fn checksum(out: &[u64]) -> u64 {
    out.iter()
        .fold(0u64, |a, &x| a.wrapping_mul(1000003).wrapping_add(x))
}

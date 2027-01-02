const MAX: usize = 60;
pub const SCALE: u128 = 1_000_000;
pub struct Design {
    pub k: usize,
    pub full: u128,
    pub balanced: u128,
    mass: [[u64; MAX + 1]; MAX + 1],
    cdf: [[u64; MAX + 1]; MAX + 1],
}
impl Design {
    pub fn new(n: usize) -> Self {
        assert!((4..=120).contains(&n) && n % 4 == 0);
        let k = n / 2;
        let h = k / 2;
        let mut choose = [[0u64; MAX + 1]; MAX + 1];
        choose[0][0] = 1;
        for i in 1..=k {
            choose[i][0] = 1;
            for j in 1..=i {
                choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j]
            }
        }
        let ways = choose[k];
        let mut mass = [[0; MAX + 1]; MAX + 1];
        let mut cdf = mass;
        for x in 0..=k {
            for i in 0..=h {
                mass[x][i] = choose[x][i] * choose[k - x][h - i];
                cdf[x][i + 1] = cdf[x][i] + mass[x][i];
            }
            assert_eq!(cdf[x][h + 1], ways[h]);
        }
        let balanced = (ways[h] as u128).pow(2);
        let full = ways.iter().map(|&v| (v as u128).pow(2)).sum();
        Self {
            k,
            full,
            balanced,
            mass,
            cdf,
        }
    }
    // A balanced redraw keeps h treated and adds h controls. For a
    // two-sided test the new responder count must lie outside (lo,hi).
    pub fn tail(&self, x: usize, y: usize) -> u128 {
        if x == y {
            return self.balanced;
        }
        let (lo, hi) = (x.min(y), x.max(y));
        let h = self.k / 2;
        let mut sum = 0;
        for i in x.saturating_sub(h)..=x.min(h) {
            let end = (lo + 1).saturating_sub(i).min(h + 1);
            let start = hi.saturating_sub(i).min(h + 1);
            let ways = self.cdf[y][end] + self.cdf[y][h + 1] - self.cdf[y][start];
            sum += self.mass[x][i] as u128 * ways as u128;
        }
        sum
    }
    pub fn direct(&self, x: usize, y: usize) -> u128 {
        let mut sum = 0;
        let h = self.k / 2;
        for i in x.saturating_sub(h)..=x.min(h) {
            for j in y.saturating_sub(h)..=y.min(h) {
                if i + j <= x.min(y) || i + j >= x.max(y) {
                    sum += self.mass[x][i] as u128 * self.mass[y][j] as u128
                }
            }
        }
        sum
    }
    pub fn all_tail(&self, x: usize, y: usize) -> u128 {
        let m = x + y;
        let mut total = 0;
        for i in m.saturating_sub(self.k)..=m.min(self.k) {
            if i <= x.min(y) || i >= x.max(y) {
                total += assignments(self.k, m, i);
            }
        }
        total
    }
}
pub fn cutoff(n: usize) -> Option<u128> {
    let passes = |a: u128| {
        let m = n as u128;
        let delta = SCALE / 20 - a;
        20 * (2 * a * (m - 2) + SCALE) <= SCALE * (m - 1)
            || 4 * (m - 2).pow(2) * delta.pow(3) >= 9 * (3 * a + 2 * delta) * SCALE.pow(2)
    };
    if !passes(0) {
        return None;
    }
    let (mut lo, mut hi) = (0, SCALE / 20 + 1);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if passes(mid) {
            lo = mid
        } else {
            hi = mid
        }
    }
    Some(lo)
}
pub fn risks(d: &Design, m: usize) -> [u128; 3] {
    let mut errors = [0; 3];
    let cutoff = cutoff(2 * d.k);
    for x in m.saturating_sub(d.k)..=m.min(d.k) {
        let y = m - x;
        let mass = assignments(d.k, m, x);
        let a = d.tail(x, y);
        let b = d.all_tail(x, y);
        if b <= d.full / 20 {
            errors[0] += mass
        }
        if a <= d.balanced / 20 {
            errors[1] += mass
        }
        if let Some(c) = cutoff {
            let threshold = d.balanced / SCALE * c + (d.balanced % SCALE) * c / SCALE;
            if a <= threshold {
                errors[2] += mass
            }
        }
    }
    errors
}

// Hold responder identities fixed and count which k units receive treatment.
fn assignments(k: usize, m: usize, x: usize) -> u128 {
    fn binomial(n: usize, r: usize) -> u128 {
        (1..=r.min(n - r)).fold(1u128, |v, i| v * (n + 1 - i) as u128 / i as u128)
    }
    binomial(m, x) * binomial(2 * k - m, k - x)
}

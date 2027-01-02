// Entry j holds the probability of a strictly greater mark. Zero is empty.
pub const N: usize = 256;
pub const L: usize = 20;
pub const R: f64 = 1. / 16.;
pub struct Layout {
    pub name: &'static str,
    pub last: usize,
    pub tail: [f64; N],
    pub h: usize,
}
impl Layout {
    pub fn new(bits: usize, name: &'static str) -> Self {
        let cap = (1 << bits) - 1;
        let h = cap / (2 * L);
        let last = if name == "split" {
            assert!(h > 0);
            h * 2 * L
        } else {
            cap
        };
        let mut tail = [0.; N];
        for (j, p) in tail.iter_mut().take(last).enumerate() {
            *p = match name {
                "split" => {
                    let level = j / h;
                    let fraction = (j % h) as f64 / h as f64;
                    let scale = 2f64.powi(-(level as i32));
                    scale * (1. - fraction * if level + 1 == 2 * L { 1. } else { 0.5 })
                }
                "binary" => 2f64.powi(-(j as i32)),
                "geometric" => 2f64.powf(-(((L + 4) * j) as f64) / (last - 1) as f64),
                _ => unreachable!(),
            };
        }
        Self {
            name,
            last,
            tail,
            h,
        }
    }
    #[inline]
    pub fn quantize(&self, x: f64) -> u8 {
        self.tail[..self.last].partition_point(|&q| q > x) as u8
    }
    pub fn tie(&self, left: &[u8], right: &[u8]) -> bool {
        assert!(self.name == "split" && left.len() == right.len() && left.len() >= 3);
        let n = (left.len() + 1) / 3;
        let h = self.h;
        let mut hist = [0usize; N];
        for &x in &left[..n] {
            hist[x as usize] += 1
        }
        let mut rank = (n - 1) / 2;
        let mut mark = 0;
        while rank >= hist[mark] {
            rank -= hist[mark];
            mark += 1
        }
        let ell = mark.div_ceil(h).min(L);
        let freq = left[n..2 * n]
            .iter()
            .filter(|&&x| x as usize <= ell * h)
            .count() as f64
            / n as f64;
        let lambda = (-freq.ln()).clamp(0.125, 8.) * (1u64 << ell) as f64;
        let mut weights = [0.; N];
        let mut threshold = 0.;
        for d in 1..=L {
            let weight = 1. / (2f64.powi(-(d as i32)) / h as f64 + R);
            for j in (ell + d - 1) * h + 1..=(ell + d) * h {
                let u = lambda * self.tail[j];
                let x = lambda * (self.tail[j - 1] - self.tail[j]);
                threshold += weight * joint_tie(x, u, 1.25 * R);
                weights[j] = weight;
            }
        }
        let mut total = 0.;
        for (&x, &y) in left[2 * n..].iter().zip(&right[2 * n..]) {
            if x == y {
                total += weights[x as usize]
            }
        }
        total > threshold * (left.len() - 2 * n) as f64
    }
}

// Nonnegative summands avoid cancellation in the shared component.
pub fn joint_tie(x: f64, u: f64, t: f64) -> f64 {
    (-(2. - t) * u).exp() * ((-x).exp_m1().powi(2) + (-(2. - t) * x).exp() * -(-t * x).exp_m1())
}

// Numerical search. The integer checker consumes only a partition and a law.
pub struct Blocks {
    pub n: usize,
    log_choose: Vec<f64>,
    values: Vec<f64>,
    pub requests: u64,
    pub evaluated: u64,
}
impl Blocks {
    pub fn new(m: usize) -> Self {
        assert!((1..=1024).contains(&m));
        let n = m + 1;
        let mut log_choose = vec![0.; n];
        for i in 1..n {
            log_choose[i] = log_choose[i - 1] + ((m + 1 - i) as f64 / i as f64).ln()
        }
        Self {
            n,
            log_choose,
            values: vec![f64::NAN; n * (n + 1) / 2],
            requests: 0,
            evaluated: 0,
        }
    }
    pub fn peak(&self, i: usize, j: usize) -> f64 {
        if i == 0 {
            return 0.;
        }
        if j == self.n {
            return 1.;
        }
        // C(m-1,k-1) = C(m,k) k/m.
        let odds =
            (self.log_choose[i] - self.log_choose[j] + (i as f64 / j as f64).ln()) / (j - i) as f64;
        1. / (1. + (-odds).exp())
    }
    pub fn point(&self, i: usize, t: f64) -> f64 {
        if t <= 0. {
            return f64::from(i == 0);
        }
        if t >= 1. {
            return if i == self.n - 1 {
                (2. - t).max(0.)
            } else {
                0.
            };
        }
        (self.log_choose[i] + i as f64 * t.ln() + (self.n - 1 - i) as f64 * (-t).ln_1p()).exp()
    }
    pub fn mass(&self, i: usize, j: usize, t: f64) -> f64 {
        if t <= 0. {
            return f64::from(i == 0);
        }
        if t >= 1. {
            return if j == self.n { (2. - t).max(0.) } else { 0. };
        }
        let k = ((self.n as f64 * t) as usize).clamp(i, j - 1);
        let odds = t / (1. - t);
        let center = self.point(k, t);
        let mut sum = center;
        let mut x = center;
        for h in (i + 1..=k).rev() {
            x *= h as f64 / ((self.n - h) as f64 * odds);
            sum += x;
            if x < 1e-19 {
                break;
            }
        }
        x = center;
        for h in k + 1..j {
            x *= (self.n - h) as f64 * odds / h as f64;
            sum += x;
            if x < 1e-19 {
                break;
            }
        }
        sum.min(1.)
    }
    pub fn weight(&mut self, i: usize, j: usize) -> f64 {
        self.requests += 1;
        let index = j * (j - 1) / 2 + i;
        let old = self.values[index];
        if !old.is_nan() {
            return old;
        }
        self.evaluated += 1;
        let v = self.mass(i, j, self.peak(i, j));
        self.values[index] = v;
        v
    }
}

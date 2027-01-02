use super::input::Item;
const MAX: usize = 16;
pub struct Summary {
    pub n: i64,
    pub degree: usize,
    pub rows: Vec<[i64; 2]>,
    pub scales: [f64; MAX],
    pub bound: f64,
}
fn powers(v: f64) -> [f64; MAX] {
    let mut p = [1.; MAX];
    for i in 1..MAX {
        p[i] = p[i - 1] * v;
    }
    p
}
impl Summary {
    pub fn new<const D: usize>(eps: f64) -> Self {
        assert!(D == 1 || D == 2);
        assert!((1e-6..=1e-2).contains(&eps));
        let e = std::f64::consts::E;
        let allowance = eps / (16. * e);
        let mut m = 0;
        let mut rem = e;
        while rem > allowance {
            m += 1;
            rem /= (m + 1) as f64;
        }
        assert!(m < MAX);
        let mut scales = [0.; MAX];
        let mut step = allowance / (m + 1) as f64;
        let mut degree = 0;
        for (k, scale) in scales.iter_mut().enumerate().take(m + 1) {
            if step >= 1. {
                break;
            }
            *scale = 1. / step;
            degree = k;
            step *= (k + 1) as f64 / (D as f64).sqrt();
        }
        let size = if D == 1 {
            degree + 1
        } else {
            (degree + 1) * (degree + 2) / 2
        };
        let bound = 2. * (allowance + rem) / (1. / e - allowance - rem);
        assert!(bound <= eps);
        Self {
            n: 0,
            degree,
            rows: vec![[0; 2]; size],
            scales,
            bound,
        }
    }
    // Caller supplies a valid deletion. Both signs use the same integer addend.
    pub fn edit<const D: usize>(&mut self, item: Item<D>, sign: i64) {
        self.n += sign;
        let a = powers(item.key[0]);
        let b = if D == 2 {
            powers(item.key[1])
        } else {
            [1.; MAX]
        };
        let mut row = 0;
        for k in 0..=self.degree {
            for j in 0..=if D == 1 { 0 } else { k } {
                let w = a[k - j] * b[j] * self.scales[k];
                let acc = &mut self.rows[row];
                acc[0] += sign * w.round_ties_even() as i64;
                acc[1] += sign * (w * item.value).round_ties_even() as i64;
                row += 1;
            }
        }
    }
    pub fn query<const D: usize>(&self, key: [f64; D]) -> f64 {
        assert!(self.n > 0);
        let mut a = [1.; MAX];
        let mut b = [1.; MAX];
        for i in 1..=self.degree {
            a[i] = a[i - 1] * key[0] / i as f64;
            if D == 2 {
                b[i] = b[i - 1] * key[1] / i as f64
            }
        }
        let (mut z, mut num) = (0., 0.);
        let mut row = 0;
        for k in 0..=self.degree {
            let step = self.scales[k].recip();
            for j in 0..=if D == 1 { 0 } else { k } {
                let w = a[k - j] * b[j] * step;
                let [count, sum] = self.rows[row];
                z += count as f64 * w;
                num += sum as f64 * w;
                row += 1;
            }
        }
        assert!(z > 0.);
        num / z
    }
    pub fn bytes(&self) -> usize {
        8 + 16 * self.rows.len()
    }
}

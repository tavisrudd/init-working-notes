// A numerical sufficient test for one retained set. Solve the normal
// equations for a correction to circular Voronoi weights by CG.
use super::gaps::TURN;
pub struct Work {
    base: Vec<f64>,
    feature: Vec<f64>,
    direction: Vec<f64>,
    residual: Vec<f64>,
    output: Vec<f64>,
    scratch: Vec<f64>,
    pub weights: Vec<f64>,
}
const TOL: f64 = 1e-10;
impl Work {
    pub fn new(n: usize, k: usize) -> Self {
        let d = 2 * k + 1;
        Self {
            base: vec![0.; n],
            feature: vec![0.; n * d],
            direction: vec![0.; d],
            residual: vec![0.; d],
            output: vec![0.; d],
            scratch: vec![0.; n],
            weights: vec![0.; n],
        }
    }
    fn basis(&mut self, x: &[u64]) {
        let n = x.len();
        let (a, b) = self.feature.split_at_mut(n);
        a.fill(1.);
        let (c, b) = b.split_at_mut(n);
        let (s, more) = b.split_at_mut(n);
        for i in 0..n {
            let left = x[if i == 0 { n - 1 } else { i - 1 }];
            let right = x[if i + 1 == n { 0 } else { i + 1 }];
            self.base[i] = ((right + TURN - left) % TURN) as f64 / (2. * TURN as f64);
            (s[i], c[i]) = (x[i] as f64 * (std::f64::consts::TAU / TURN as f64)).sin_cos();
        }
        let mut prev: (&[f64], &[f64]) = (c, s);
        for pair in more.chunks_exact_mut(2 * n) {
            let (a, b) = pair.split_at_mut(n);
            for i in 0..n {
                a[i] = prev.0[i].mul_add(c[i], -prev.1[i] * s[i]);
                b[i] = prev.0[i].mul_add(s[i], prev.1[i] * c[i]);
            }
            prev = (a, b);
        }
    }
    fn defect(&mut self) -> f64 {
        let mut peak = 0f64;
        for (j, row) in self.feature.chunks_exact(self.weights.len()).enumerate() {
            let v = f64::from(j == 0) - dot(row, &self.weights);
            self.residual[j] = v;
            peak = peak.max(v.abs());
        }
        peak
    }
    pub fn solve(&mut self, x: &[u64]) -> Option<usize> {
        self.basis(x);
        let mut total = 0;
        for _ in 0..8 {
            total += self.correct()?;
            if self.weights.iter().all(|&v| v.is_finite() && v > 0.) {
                return (self.defect() < TOL).then_some(total);
            }
            // A negative weight is expensive in the next weighted solve.
            // This retry is heuristic. Failure supplies no separation witness.
            for (a, &v) in self.base.iter_mut().zip(&self.weights) {
                if v <= 0. {
                    *a *= 0.02
                }
            }
        }
        None
    }
    fn correct(&mut self) -> Option<usize> {
        self.weights.copy_from_slice(&self.base);
        let n = self.weights.len();
        if self.defect() < TOL && self.weights.iter().all(|&v| v > 0.) {
            return Some(0);
        }
        self.direction.copy_from_slice(&self.residual);
        let mut norm = dot(&self.residual, &self.residual);
        for step in 1..=80 {
            self.scratch.fill(0.);
            for (&d, row) in self.direction.iter().zip(self.feature.chunks_exact(n)) {
                for (y, &v) in self.scratch.iter_mut().zip(row) {
                    *y = d.mul_add(v, *y)
                }
            }
            for (y, &v) in self.scratch.iter_mut().zip(&self.base) {
                *y *= v
            }
            for (y, row) in self.output.iter_mut().zip(self.feature.chunks_exact(n)) {
                *y = dot(row, &self.scratch);
            }
            let scale = norm / dot(&self.direction, &self.output);
            if !scale.is_finite() {
                return None;
            }
            for (w, &v) in self.weights.iter_mut().zip(&self.scratch) {
                *w = scale.mul_add(v, *w)
            }
            for (r, &v) in self.residual.iter_mut().zip(&self.output) {
                *r = (-scale).mul_add(v, *r)
            }
            let next = dot(&self.residual, &self.residual);
            if next < TOL * TOL * 0.01 {
                return Some(step);
            }
            let beta = next / norm;
            for (d, &r) in self.direction.iter_mut().zip(&self.residual) {
                *d = beta.mul_add(*d, r)
            }
            norm = next;
        }
        None
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = [0.; 8];
    let n = a.len() / 8 * 8;
    for (x, y) in a[..n].chunks_exact(8).zip(b[..n].chunks_exact(8)) {
        for i in 0..8 {
            acc[i] = x[i].mul_add(y[i], acc[i])
        }
    }
    let mut sum: f64 = acc.iter().sum();
    for (&x, &y) in a[n..].iter().zip(&b[n..]) {
        sum = x.mul_add(y, sum)
    }
    sum
}

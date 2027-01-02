use super::oracle::*;
const LEVELS: usize = 64;
struct Axis {
    values: Vec<f64>,
    bands: [(usize, usize); LEVELS],
    queries: usize,
    vertical: bool,
}
impl Axis {
    fn new(n: usize, vertical: bool) -> Self {
        let mut values = vec![f64::NAN; n + 1];
        values[0] = 1.;
        values[n] = -1.;
        Self {
            values,
            bands: [(0, n); LEVELS],
            queries: 0,
            vertical,
        }
    }
    fn ask(&mut self, i: usize, x: &[f64], model: &Model) -> f64 {
        if self.values[i].is_nan() {
            self.values[i] = if self.vertical {
                model.observe(0., x[i])
            } else {
                model.observe(x[i], 0.)
            };
            self.queries += 1;
        }
        self.values[i]
    }
    fn narrow(&mut self, b: usize, x: &[f64], model: &Model) {
        for j in 0..LEVELS {
            let (l, r) = self.bands[j];
            let n = (r - l).min(b);
            let mut found = false;
            let threshold = (j + 1) as f64 * H;
            let mut prev = l;
            // Query all dividers. The batch cannot stop early based on a reply.
            for a in 1..=n {
                let index = l + (r - l) * a / n;
                if self.ask(index, x, model) < threshold && !found {
                    self.bands[j] = (prev, index);
                    found = true;
                }
                prev = index;
            }
            assert!(found)
        }
    }
    fn remaining(&self, n: usize) -> Vec<usize> {
        let mut keep = vec![false; n];
        keep[0] = true;
        keep[n - 1] = true;
        for &(l, r) in &self.bands {
            for v in &mut keep[l..=r.min(n - 1)] {
                *v = true
            }
        }
        keep.into_iter()
            .enumerate()
            .filter_map(|(i, b)| b.then_some(i))
            .collect()
    }
}
pub struct Surface {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    values: Vec<f64>,
    pub axis: usize,
    pub product: usize,
    pub rounds: usize,
}
impl Surface {
    pub fn query(&self, x: f64, y: f64) -> f64 {
        let a = self.x.partition_point(|&t| t <= x) - 1;
        let b = self.y.partition_point(|&t| t <= y) - 1;
        let z = self.values[a * self.y.len() + b];
        assert!(z.is_finite());
        z
    }
    pub fn build(model: &Model, w: usize, s: usize) -> Self {
        let front = s >= 6;
        let s = if front { s - 4 } else { s };
        let mesh = mesh(w);
        let n = mesh.len();
        let mut ax = Axis::new(n, false);
        let mut ay = Axis::new(n, true);
        let rounds = if s == 0 {
            n.next_power_of_two().ilog2() as usize + 1
        } else {
            s
        };
        let b = if s == 0 {
            2
        } else {
            (w as f64).powf(1. / (s as f64 - 0.5)).ceil().max(2.) as usize
        };
        let branching = if front {
            ((n as f64 / LEVELS as f64).powf(1. / (s - 1) as f64).ceil() as usize).max(2)
        } else {
            b
        };
        for batch in 1..rounds {
            let b = if front && batch == 1 {
                LEVELS * branching
            } else {
                branching
            };
            ax.narrow(b, &mesh, model);
            ay.narrow(b, &mesh, model);
        }
        let left = ax.remaining(n);
        let right = ay.remaining(n);
        let x: Vec<_> = left.iter().map(|&i| mesh[i]).collect();
        let y: Vec<_> = right.iter().map(|&i| mesh[i]).collect();
        let mut values = vec![f64::NAN; left.len() * right.len()];
        let mut product = 0;
        for (a, &i) in left.iter().enumerate() {
            values[a * right.len()] = ax.ask(i, &mesh, model);
        }
        for (j, &k) in right.iter().enumerate() {
            values[j] = ay.ask(k, &mesh, model);
        }
        for (a, &u) in x.iter().enumerate().skip(1) {
            for (j, &v) in y.iter().enumerate().skip(1) {
                if !inside(u, v) {
                    break;
                }
                values[a * y.len() + j] = model.observe(u, v);
                product += 1;
            }
        }
        Self {
            x,
            y,
            axis: ax.queries + ay.queries,
            product,
            rounds,
            values,
        }
    }
    pub fn calls(&self) -> usize {
        self.axis + self.product
    }
}
// Count the full nonadaptive grid without materializing all its values.
pub fn full_count(w: usize) -> usize {
    let grid = mesh(w);
    let mut last = grid.len();
    let mut sum = 0;
    for &x in &grid {
        while !inside(x, grid[last - 1]) {
            last -= 1
        }
        sum += last;
    }
    sum - 1
}
impl Surface {
    pub fn samples(&self) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        self.values.iter().enumerate().filter_map(move |(i, &v)| {
            v.is_finite()
                .then(|| (self.x[i / self.y.len()], self.y[i % self.y.len()], v))
        })
    }
}

// A fixed 45% mass at the origin keeps the transform at least 0.45.
pub const H: f64 = 1. / 64.;
pub const ETA: f64 = 1. / 1024.;
pub struct Model {
    pub terms: [[f64; 3]; 5],
}
impl Model {
    pub fn new(w: usize, case: usize) -> Self {
        let powers = match case {
            0 => [
                [0.03, 0.98],
                [0.25, 0.71],
                [0.50, 0.51],
                [0.76, 0.28],
                [1., 0.01],
            ],
            1 => [
                [0.03, 0.01],
                [0.25, 0.28],
                [0.50, 0.51],
                [0.76, 0.71],
                [1., 0.98],
            ],
            2 => [
                [0.01, 0.01],
                [0.02, 0.94],
                [0.97, 0.99],
                [0.99, 0.93],
                [1., 1.],
            ],
            _ => unreachable!(),
        };
        Self {
            terms: powers.map(|[x, y]| [(w as f64 * x).exp(), (w as f64 * y).exp(), 0.11]),
        }
    }
    pub fn exact(&self, x: f64, y: f64) -> f64 {
        0.45 + self
            .terms
            .iter()
            .map(|[a, b, c]| c * (-(x * a + y * b)).exp())
            .sum::<f64>()
    }
    pub fn observe(&self, x: f64, y: f64) -> f64 {
        (self.exact(x, y) / (2. * ETA)).round_ties_even() * (2. * ETA)
    }
}
pub fn mesh(w: usize) -> Vec<f64> {
    let n = (w + 1) * 64;
    let mut points = Vec::with_capacity(n + 1);
    for j in 0..=n {
        let length = j as f64 * H;
        let x = if length <= 1. {
            length * (-(w as f64)).exp()
        } else {
            (length - 1. - w as f64).exp()
        };
        points.push(x)
    }
    points
}
pub fn inside(x: f64, y: f64) -> bool {
    x.min(y) <= 1. - x.max(y)
}

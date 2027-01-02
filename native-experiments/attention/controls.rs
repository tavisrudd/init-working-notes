use super::{input::*, random::Random};
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Packed<const D: usize> {
    key: [i16; D],
    pub(super) value: i16,
}
impl<const D: usize> From<Item<D>> for Packed<D> {
    fn from(x: Item<D>) -> Self {
        let pack = |v: f64| (v * 32767.).round_ties_even() as i16;
        Self {
            key: x.key.map(pack),
            value: pack(x.value),
        }
    }
}
pub fn packed<const D: usize>(items: &[Packed<D>], q: [f64; D]) -> f64 {
    let scaled = q.map(|x| x / 32767.);
    let (mut num, mut z) = (0., 0.);
    for x in items {
        let w = dot(x.key.map(f64::from), scaled).exp();
        num += w * x.value as f64;
        z += w;
    }
    num / (32767. * z)
}
// exp(q·x) = exp((|q|²+|x|²)/2) E cos(w·(q-x)), w standard normal.
// The query factor cancels. Keep sine and cosine for both channels.
pub struct Fourier<const D: usize> {
    pub rows: Vec<[f64; 4]>,
    frequencies: Vec<[f64; D]>,
}
impl<const D: usize> Fourier<D> {
    pub fn new(bytes: usize) -> Self {
        let mut rng = Random(40903);
        let count = bytes / 32;
        let frequencies = (0..count)
            .map(|_| {
                std::array::from_fn(|_| {
                    (-2. * rng.open().ln()).sqrt() * (std::f64::consts::TAU * rng.open()).cos()
                })
            })
            .collect();
        Self {
            rows: vec![[0.; 4]; count],
            frequencies,
        }
    }
    pub fn edit(&mut self, x: Item<D>, sign: f64) {
        let weight = sign * (0.5 * dot(x.key, x.key)).exp();
        for (acc, &w) in self.rows.iter_mut().zip(&self.frequencies) {
            let (s, c) = dot(w, x.key).sin_cos();
            let (a, b) = (s * weight, c * weight);
            acc[0] += a;
            acc[1] += b;
            acc[2] += a * x.value;
            acc[3] += b * x.value;
        }
    }
    pub fn query(&self, q: [f64; D]) -> Option<f64> {
        let (mut num, mut z) = (0., 0.);
        for (&[a, b, c, d], &w) in self.rows.iter().zip(&self.frequencies) {
            let (sin, cos) = dot(q, w).sin_cos();
            z += a * sin + b * cos;
            num += c * sin + d * cos;
        }
        (z > 0.).then_some(num / z)
    }
}

// A direct packed-store competitor. Reuse every decoded key across a tile
// of queries and evaluate a degree-11 polynomial on the bounded dots.
pub fn tile<const D: usize>(items: &[Packed<D>], queries: &[[f64; D]]) -> f64 {
    const W: usize = 16;
    assert_eq!(queries.len() % W, 0);
    let mut total = 0.;
    for chunk in queries.chunks_exact(W) {
        let mut x = [0.; W];
        let mut y = [0.; W];
        for lane in 0..W {
            x[lane] = chunk[lane][0] / 32767.;
            if D == 2 {
                y[lane] = chunk[lane][1] / 32767.;
            }
        }
        let mut num = [0.; W];
        let mut z = [0.; W];
        for item in items {
            let a = item.key[0] as f64;
            let b = if D == 2 { item.key[1] as f64 } else { 0. };
            let v = item.value as f64;
            for l in 0..W {
                let u = a.mul_add(x[l], b * y[l]);
                let u2 = u * u;
                let u4 = u2 * u2;
                let low = u.mul_add(1., 1.);
                let mid = u.mul_add(1. / 6., 0.5);
                let high = u.mul_add(1. / 120., 1. / 24.);
                let h6 = u.mul_add(1. / 5040., 1. / 720.);
                let h8 = u.mul_add(1. / 362880., 1. / 40320.);
                let h10 = u.mul_add(1. / 39916800., 1. / 3628800.);
                let w = u4.mul_add(
                    u4.mul_add(u2.mul_add(h10, h8), u2.mul_add(h6, high)),
                    u2.mul_add(mid, low),
                );
                num[l] = w.mul_add(v, num[l]);
                z[l] += w;
            }
        }
        for i in 0..W {
            total += num[i] / (32767. * z[i])
        }
    }
    total
}

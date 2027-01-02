use super::random::Random;
pub const TURN: u64 = 1 << 52;
pub const RATIOS: [usize; 5] = [75, 100, 150, 200, 300];
pub fn count(k: usize, h: usize, ratio: usize) -> usize {
    // Finite reference scale solves x - h + h log(h/x) = log k.
    let d = (k as f64).ln();
    let mut x = d;
    if h > 0 {
        let a = h as f64;
        let (mut lo, mut hi) = (a, 8. * (a + d));
        for _ in 0..64 {
            let z = (lo + hi) * 0.5;
            if z - a + a * (a / z).ln() >= d {
                hi = z
            } else {
                lo = z
            }
        }
        x = hi;
    }
    (ratio as f64 / 100. * k as f64 * x).ceil() as usize
}
pub fn sample(data: &mut [u64], seed: u64) {
    let mut rng = Random(seed);
    for x in data {
        *x = rng.next() >> 12
    }
}
pub fn seed(k: usize, h: usize, ratio: usize, i: usize) -> u64 {
    57771 + ((k as u64) << 40) + ((h as u64) << 32) + ((ratio as u64) << 20) + i as u64
}
#[derive(Clone, Copy)]
pub struct Arc {
    pub start: usize,
    pub length: u64,
}
impl Arc {
    pub fn fails(self, k: usize) -> bool {
        self.length * (k as u64 + 1) > TURN
    }
}
// The largest exposed gap spans exactly h+1 adjacent spacings. Keep its endpoints.
pub fn largest(sorted: &[u64], h: usize) -> Arc {
    let n = sorted.len();
    assert!(h + 1 < n);
    let mut best = Arc {
        start: 0,
        length: 0,
    };
    for i in 0..n {
        let j = i + h + 1;
        let end = if j < n {
            sorted[j]
        } else {
            TURN + sorted[j - n]
        };
        let length = end - sorted[i];
        if length > best.length {
            best = Arc { start: i, length }
        }
    }
    best
}
pub fn survivors(sorted: &[u64], arc: Arc, out: &mut [u64]) {
    let offset = (arc.start + sorted.len() - out.len() + 1) % sorted.len();
    let n = (sorted.len() - offset).min(out.len());
    out[..n].copy_from_slice(&sorted[offset..offset + n]);
    let tail = out.len() - n;
    out[n..].copy_from_slice(&sorted[..tail]);
}

pub const TOTAL: u32 = 1 << 20;
#[derive(Clone)]
pub struct Model {
    pub n: usize,
    pub weights: Vec<u32>,
    pub emission: Vec<u8>,
}
#[derive(Debug, PartialEq)]
pub enum Reject {
    Shape,
    Emission,
    Mass,
    Transition,
}
impl Model {
    // Integer weights define transition and binary-emission probabilities
    // with denominators 2^20 and 256. Blocks are contiguous.
    pub fn fixture(groups: usize, width: usize, sparse: bool) -> Self {
        let n = groups * width;
        let mut weights = vec![0; n * n];
        let emission = (0..n)
            .map(|i| (16 + (i / width * 113 + 7) % 225) as u8)
            .collect();
        for g in 0..groups {
            for h in 0..groups {
                let dist = g.abs_diff(h);
                if g == h || (sparse && dist != 1 && dist != groups - 1) {
                    continue;
                }
                let mass = if sparse {
                    131072
                } else {
                    (131072 / groups) * (1 + (g * 17 + h * 23 + g * h) % 5)
                };
                for u in 0..width {
                    let i = g * width + u;
                    let j = h * width;
                    let a = (u * 5 + 3 * h + g) % width;
                    let b = (u + g * 3 + h + 1) % width;
                    let mix = if sparse { 0 } else { mass / (2 * width) };
                    for x in &mut weights[i * n + j..i * n + j + width] {
                        *x = mix as u32;
                    }
                    let rest = mass - width * mix;
                    weights[i * n + j + a] += (rest / 2) as u32;
                    weights[i * n + j + b] += (rest - rest / 2) as u32;
                }
            }
        }
        for (i, row) in weights.chunks_exact_mut(n).enumerate() {
            let rest = TOTAL - row.iter().sum::<u32>();
            row[i] = rest * 3 / 4;
            row[i / width * width + (i + 1) % width] += rest - rest * 3 / 4;
        }
        Self {
            n,
            weights,
            emission,
        }
    }
    pub fn reduce(&self, w: usize) -> Result<Self, Reject> {
        if w == 0
            || self.n == 0
            || self.n % w != 0
            || self.emission.len() != self.n
            || self.weights.len() != self.n * self.n
        {
            return Err(Reject::Shape);
        }
        let n = self.n / w;
        let mut weights = vec![0; n * n];
        let mut emission = vec![0; n];
        for (i, row) in self.weights.chunks_exact(self.n).enumerate() {
            let g = i / w;
            if i % w == 0 {
                emission[g] = self.emission[i]
            } else if self.emission[i] != emission[g] {
                return Err(Reject::Emission);
            }
            let mut total = 0;
            for (h, block) in row.chunks_exact(w).enumerate() {
                let mass = block.iter().map(|&x| u64::from(x)).sum::<u64>();
                total += mass;
                if mass > TOTAL as u64 {
                    return Err(Reject::Mass);
                }
                if i % w == 0 {
                    weights[g * n + h] = mass as u32
                } else if weights[g * n + h] != mass as u32 {
                    return Err(Reject::Transition);
                }
            }
            if total != TOTAL as u64 {
                return Err(Reject::Mass);
            }
        }
        Ok(Self {
            n,
            weights,
            emission,
        })
    }
}
pub fn initial(n: usize) -> Vec<f64> {
    let mut x: Vec<_> = (0..n).map(|i| (1 + (i * 73 + 51) % 179) as f64).collect();
    let s = x.iter().sum::<f64>();
    for v in &mut x {
        *v /= s
    }
    x
}
pub fn aggregate(x: &[f64], width: usize) -> Vec<f64> {
    x.chunks_exact(width).map(|row| row.iter().sum()).collect()
}
pub fn observations(n: usize) -> Vec<bool> {
    let mut x = 18975633113467u64;
    (0..n)
        .map(|_| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
            x >> 63 == 1
        })
        .collect()
}

use super::layout::*;
#[derive(Clone, Copy, Default)]
struct Bin {
    same: u32,
    low: u32,
    high: u32,
}
#[derive(Clone, Copy, Default)]
struct Term {
    bin: Bin,
    tail: f64,
    mass: f64,
}
pub struct Counts {
    terms: [Term; N],
    len: usize,
}
impl Counts {
    pub fn new(q: &Layout, left: &[u8], right: &[u8]) -> Self {
        assert_eq!(left.len(), right.len());
        let mut bins = [Bin::default(); N];
        for (&a, &b) in left.iter().zip(right) {
            if a == b {
                bins[a as usize].same += 1
            } else {
                bins[a.min(b) as usize].low += 1;
                bins[a.max(b) as usize].high += 1
            }
        }
        let mut terms = [Term::default(); N];
        let mut len = 0;
        for (j, bin) in bins.into_iter().enumerate().take(q.last + 1) {
            if bin.same + bin.low + bin.high == 0 {
                continue;
            }
            terms[len] = Term {
                bin,
                tail: q.tail[j],
                mass: if j == 0 {
                    0.
                } else {
                    q.tail[j - 1] - q.tail[j]
                },
            };
            len += 1;
        }
        Self { terms, len }
    }
    // Higher unequal mark comes from private keys, lower from the full opposite side.
    pub fn score(&self, t: f64, load: f64) -> f64 {
        let mut z = 0.;
        for &Term { bin, tail, mass } in &self.terms[..self.len] {
            let u = tail * load;
            let x = mass * load;
            z -= u * (bin.low as f64 + (1. - t) * bin.high as f64 + (2. - t) * bin.same as f64);
            if mass == 0. {
                continue;
            }
            if bin.low != 0 {
                z += bin.low as f64 * (-(-x).exp_m1()).ln();
            }
            if bin.high != 0 {
                z += bin.high as f64 * (-(-(1. - t) * x).exp_m1()).ln();
            }
            if bin.same != 0 {
                z += bin.same as f64 * joint_tie(x, 0., t).ln();
            }
        }
        z
    }
    pub fn profile(&self, t: f64) -> f64 {
        // Bounded numerical search, retaining endpoints and best grid point.
        let mut best = f64::NEG_INFINITY;
        let mut at = 0;
        for k in 0..=L {
            let val = self.score(t, (1u64 << k) as f64);
            if val > best {
                best = val;
                at = k
            }
        }
        let mut lo = at.saturating_sub(1) as f64;
        let mut hi = (at + 1).min(L) as f64;
        const G: f64 = 0.6180339887498949;
        let f = |l: f64| self.score(t, l.exp2());
        let mut a = hi - G * (hi - lo);
        let mut b = lo + G * (hi - lo);
        let (mut fa, mut fb) = (f(a), f(b));
        for _ in 0..22 {
            if fa < fb {
                lo = a;
                a = b;
                fa = fb;
                b = lo + G * (hi - lo);
                fb = f(b)
            } else {
                hi = b;
                b = a;
                fb = fa;
                a = hi - G * (hi - lo);
                fa = f(a)
            }
        }
        best.max(fa).max(fb)
    }
    pub fn decision(&self) -> bool {
        self.profile(2. * R) > self.profile(R)
    }
}

impl Counts {
    // Maximize product of both marginals as a cheap nuisance estimate.
    // This ignores dependence only during estimation of the common rate.
    pub fn rate(&self) -> f64 {
        let terms = &self.terms[..self.len];
        let mut occupied = 0.;
        let mut tails = 0.;
        let mut correction = 0.;
        for &Term { bin, tail, mass } in terms {
            let n = (2 * bin.same + bin.high + bin.low) as f64;
            tails += n * tail;
            if mass > 0. {
                occupied += n;
                correction += n * mass * 0.5;
            }
        }
        let cap = (1u64 << L) as f64;
        if tails == 0. {
            return cap;
        }
        let mut rate = (occupied / (tails + correction)).clamp(1., cap);
        for _ in 0..4 {
            let mut grad = -rate * tails;
            let mut slope = grad;
            for &Term { bin, mass, .. } in terms {
                let x = rate * mass;
                if mass == 0. || x > 60. {
                    continue;
                }
                let n = (2 * bin.same + bin.high + bin.low) as f64;
                let s = x / x.exp_m1();
                grad += n * s;
                slope += n * s * (1. - x - s);
            }
            if slope >= 0. {
                break;
            }
            let delta = (-grad / slope).clamp(-1., 1.);
            let next = (rate * delta.exp()).clamp(1., cap);
            if next == rate {
                break;
            }
            rate = next;
            if delta.abs() < 1e-8 {
                break;
            }
        }
        rate
    }
    pub fn plug_in(&self) -> bool {
        let rate = self.rate();
        self.score(2. * R, rate) > self.score(R, rate)
    }
}

// Independent uniform priors. Input is (conversions, visitors) for A and B.
include!("table.rs");
#[derive(Clone, Copy)]
struct Density {
    s: f64,
    f: f64,
    offset: f64,
    mean: f64,
    sd: f64,
}
impl Density {
    fn new(s: u32, n: u32) -> Self {
        let f = (n - s) as f64;
        let s = s as f64;
        let t = n as f64 + 2.;
        let mean = (s + 1.) / t;
        let sd = (mean * (1. - mean) / (t + 1.)).sqrt();
        let m = s / (n as f64).max(1.);
        let offset = if f * s == 0. {
            0.
        } else {
            s * m.ln() + f * (-m).ln_1p()
        };
        Self {
            s,
            f,
            offset,
            mean,
            sd,
        }
    }
    fn val(self, x: f64) -> f64 {
        if x <= 0. || x >= 1. {
            return 0.;
        }
        (self.s * x.ln() + self.f * (-x).ln_1p() - self.offset).exp()
    }
}
fn dot(x: &[f64; 16], y: &[f64; 16]) -> f64 {
    let mut a = [0.; 4];
    for i in 0..16 {
        a[i % 4] += x[i] * y[i];
    }
    (a[0] + a[1]) + (a[2] + a[3])
}
// Integrate A(t) against cumulative B(t-d), and B(t+d) against
// cumulative A(t). Compute all three normalizers on the same partition.
pub fn compare(sa: u32, na: u32, sb: u32, nb: u32, d: f64) -> [f64; 3] {
    assert!(sa <= na && sb <= nb && (0.0..=1.).contains(&d));
    let a = Density::new(sa, na);
    let b = Density::new(sb, nb);
    let mut points = [0.; 64];
    let mut k = 0;
    for (dist, shift) in [(a, 0.), (b, d), (b, -d)] {
        for x in [0., 1.] {
            points[k] = x + shift;
            k += 1
        }
        if na as u64 + nb as u64 > 28 {
            for z in [
                -40., -24., -14., -8., -4., -2., 0., 2., 4., 8., 14., 24., 40.,
            ] {
                let x = dist.mean + z * dist.sd;
                if x > 0. && x < 1. {
                    points[k] = x + shift;
                    k += 1
                }
            }
        }
    }
    points[..k].sort_unstable_by(f64::total_cmp);
    let (mut ma, mut ml, mut mr) = (0., 0., 0.);
    let (mut left, mut right) = (0., 0.);
    for pair in points[..k].windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        let width = hi - lo;
        if width <= 0. {
            continue;
        }
        let mut aa = [0.; 16];
        let mut bl = [0.; 16];
        let mut br = [0.; 16];
        for j in 0..16 {
            let t = lo + width * X[j];
            aa[j] = a.val(t) * width;
            bl[j] = b.val(t - d) * width;
            br[j] = b.val(t + d) * width;
        }
        let da = dot(&W, &aa);
        let dl = dot(&W, &bl);
        let dr = dot(&W, &br);
        left += da * ml;
        right += dr * ma;
        if da > 0. && dl > 0. {
            for i in 0..16 {
                left += W[i] * aa[i] * dot(&M[i], &bl)
            }
        }
        if da > 0. && dr > 0. {
            for i in 0..16 {
                right += W[i] * br[i] * dot(&M[i], &aa)
            }
        }
        ma += da;
        ml += dl;
        mr += dr;
    }
    let l = (left / (ma * ml)).clamp(0., 1.);
    let r = (right / (ma * mr)).clamp(0., 1.);
    let mid = if d == 0. { 0. } else { (1. - l - r).max(0.) };
    let total = l + mid + r;
    [l / total, mid / total, r / total]
}
#[no_mangle]
pub extern "C" fn probability(sa: u32, na: u32, sb: u32, nb: u32, d: f64, i: usize) -> f64 {
    compare(sa, na, sb, nb, d)[i]
}

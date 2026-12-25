//! Simulation of the race at a corner with several exponents, and of samples near a corner. Usage: corner [REPS] [REPS3], seed fixed below.
//!
//! Part A. N independent points (u,v) = (Finv(f), Ginv(g)), f and g independent uniforms. Only points with no point below them
//! in both coordinates can be vertices, so we generate exactly these: in order of f, the ranks of the records of g have
//! geometric gaps, and order statistics of N uniforms are ratios of Gamma sums. This is exact in law and costs O(log N),
//! so N = 10^12 is possible. `direct` generates all N points, as a test of this shortcut.
//! Prints the mean number of vertices minimising v+ru for some r>0, and its slope in log N between successive N.
//! For N = 10^12 also, on the middle half of the range of log r: changes per unit of log r, and the means of x+x' and xx'
//! with x = ru/(ru+v) at a change (theory: (2l+1)/(l+m+1) and the mean determinant of the Jacobi matrix).
//! Part B. The process itself in three dimensions, exponents (1,1,1), theta = (0,1,2.5): changes for tau in [0,1],
//! counted on a grid of 2000 steps (two changes within one step are missed).
struct Rng64(u64);
impl Rng64 {
    fn open(&mut self) -> f64 { // splitmix64, value in (0,1)
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.0 + 5.6e-17
    }
    fn exp(&mut self) -> f64 { -self.open().ln() }
    fn normal(&mut self) -> f64 { (2.0 * self.exp()).sqrt() * (2.0 * std::f64::consts::PI * self.open()).cos() }
    fn gamma(&mut self, a: f64) -> f64 { // shape a >= 1, scale 1, by the method of Marsaglia and Tsang
        let d = a - 1.0 / 3.0; let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal(); let v = (1.0 + c * x).powi(3);
            if v > 0.0 && self.open().ln() < 0.5 * x * x + d - d * v + d * v.ln() { return d * v; }
        }
    }
}

type P = (f64, f64);

fn hull(ps: &[P], h: &mut Vec<P>) {
    h.clear();
    for &p in ps {
        while h.len() > 1 {
            let (a, b) = (h[h.len() - 2], h[h.len() - 1]);
            if (b.0 - a.0) * (p.1 - a.1) <= (b.1 - a.1) * (p.0 - a.0) { h.pop(); } else { break; }
        }
        h.push(p);
    }
}

fn records(n: f64, rng: &mut Rng64, out: &mut Vec<P>) {
    out.clear();
    let mut k = 1.0;
    let mut s: f64 = rng.exp();
    let mut g: f64 = rng.open();
    loop {
        out.push((s, g));
        let w: f64 = rng.open();
        let j = (w.ln() / (-g).ln_1p()).ceil().max(1.0);
        if k + j > n { break; }
        k += j;
        s += rng.gamma(j);
        let z: f64 = rng.open();
        g *= z;
    }
    let total = s + rng.gamma(n + 1.0 - k);
    for p in out.iter_mut() { p.0 /= total; }
}

fn direct(n: usize, rng: &mut Rng64, out: &mut Vec<P>) {
    let mut a: Vec<P> = (0..n).map(|_| (rng.open(), rng.open())).collect();
    a.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    out.clear();
    let mut low = 2.0;
    for p in a { if p.1 < low { low = p.1; out.push(p); } }
}

fn big_r(x: f64) -> f64 { (lgamma(x + 0.5) - lgamma(x)).exp() / std::f64::consts::PI.sqrt() }
fn lgamma(x: f64) -> f64 {
    if x < 10.0 { return lgamma(x + 1.0) - x.ln(); }
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI).ln() + 1.0 / (12.0 * x) - 1.0 / (360.0 * x.powi(3)) + 1.0 / (1260.0 * x.powi(5))
}

fn main() {
    let arg = |i: usize, d: usize| std::env::args().nth(i).map_or(d, |s| s.parse().unwrap());
    let (reps, reps3) = (arg(1, 400_000), arg(2, 60_000));
    let mut rng = Rng64(20261225);
    let (mut ps, mut h) = (vec![], vec![]);
    type M = fn(f64) -> f64;
    let cases: [(&str, f64, f64, M, M); 4] = [
        ("l=1/2 m=1, pure powers", 0.5, 1.0, |f| f * f, |g| g),
        ("l=1/2 m=1, with logarithmic factors", 0.5, 1.0, |f| (f / (1.0 - f.ln())).powi(2), |g| g * (1.0 - g.ln())),
        ("l=1 m=1, uniform in a square", 1.0, 1.0, |f| f, |g| g),
        ("l=3/2 m=1/2, pure powers", 1.5, 0.5, |f| f.powf(1.0 / 1.5), |g| g * g),
    ];
    for (name, l, m, fi, gi) in cases {
        let rate = big_r(l) * big_r(m) / big_r(l + m);
        println!("A. {name}: formula per log N {:.5}, per log slope {:.5}", (1.0 / l + 1.0 / m) * rate, rate);
        let mut last: Option<(f64, f64, f64)> = None;
        for n in [1e2, 1e4, 1e6, 1e9, 1e12] {
            let (mut c, mut c2) = (0.0, 0.0);
            let (mut e, mut e2, mut tr, mut tr2, mut de, mut de2) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            let ln = f64::ln(n);
            // range of log r is (-1/m, 1/l) log N; keep its middle half
            let (lo, hi) = ((-0.75 / m + 0.25 / l) * ln, (0.75 / l - 0.25 / m) * ln);
            for _ in 0..reps {
                records(n, &mut rng, &mut ps);
                for p in ps.iter_mut() { *p = (fi(p.0), gi(p.1)); }
                hull(&ps, &mut h);
                let k = h.len() as f64; c += k; c2 += k * k;
                let mut w = 0.0;
                for q in h.windows(2) {
                    let r = (q[0].1 - q[1].1) / (q[1].0 - q[0].0);
                    if r.ln() < lo || r.ln() > hi { continue; }
                    w += 1.0;
                    let x = r * q[0].0 / (r * q[0].0 + q[0].1);
                    let y = r * q[1].0 / (r * q[1].0 + q[1].1);
                    tr += x + y; tr2 += (x + y) * (x + y); de += x * y; de2 += x * x * y * y;
                }
                e += w; e2 += w * w;
            }
            let rr = reps as f64;
            let mean = c / rr; let se = ((c2 / rr - mean * mean) / rr).sqrt();
            print!("  N=1e{:<2} mean {:.4} +- {:.4}", n.log10().round(), mean, se);
            if let Some((n0, m0, s0)) = last { let d = (n / n0).ln(); print!("  slope {:.5} +- {:.5}", (mean - m0) / d, se.hypot(s0) / d); }
            println!();
            last = Some((n, mean, se));
            if n > 1e11 {
                let w = hi - lo; let em = e / rr;
                println!("  middle: changes per log slope {:.5} +- {:.5}", em / w, ((e2 / rr - em * em) / rr).sqrt() / w);
                let s = l + m; let (a, b) = (tr / e, de / e);
                println!("  at a change: E(x+x') {:.5} +- {:.5}, Jacobi {:.5}; E(xx') {:.5} +- {:.5}, Jacobi {:.5}",
                    a, ((tr2 / e - a * a) / e).sqrt(), (2.0 * l + 1.0) / (s + 1.0),
                    b, ((de2 / e - b * b) / e).sqrt(), (2.0 * l + 1.0) * 2.0 * l / ((2.0 * s + 2.0) * (2.0 * s + 1.0)));
            }
        }
    }
    for n in [100usize, 1000] {
        let mut a = [0.0; 4];
        for _ in 0..reps / 4 {
            direct(n, &mut rng, &mut ps); for p in ps.iter_mut() { p.0 *= p.0; } hull(&ps, &mut h);
            let k = h.len() as f64; a[0] += k; a[1] += k * k;
            records(n as f64, &mut rng, &mut ps); for p in ps.iter_mut() { p.0 *= p.0; } hull(&ps, &mut h);
            let k = h.len() as f64; a[2] += k; a[3] += k * k;
        }
        let q = (reps / 4) as f64; let (x, y) = (a[0] / q, a[2] / q);
        println!("shortcut test, l=1/2 m=1, N={n}: all points {x:.4}, records only {y:.4}, difference {:+.2} standard errors",
            (x - y) / (((a[1] / q - x * x) + (a[3] / q - y * y)) / q).sqrt());
    }
    // Part B: intensity 1 on (0,inf)^3, number of points with u1+u2+u3 <= h has mean h^3/6
    const G: usize = 2000;
    let th = [0.0, 1.0, 2.5];
    let ex: Vec<[f64; 3]> = (0..=G).map(|j| { let t = j as f64 / G as f64; [f64::exp(th[0] * t), f64::exp(th[1] * t), f64::exp(th[2] * t)] }).collect();
    let (mut c, mut c2) = (0.0, 0.0);
    let mut pts: Vec<[f64; 3]> = vec![];
    for _ in 0..reps3 {
        pts.clear();
        let (mut mass, mut best) = (0.0, f64::INFINITY);
        loop {
            let e: f64 = rng.exp(); mass += e;
            let hh = f64::cbrt(6.0 * mass);
            if hh > best { break; } // S_tau >= S_0 = hh, and a winner has S_tau <= least S_1
            let y: [f64; 3] = [rng.exp(), rng.exp(), rng.exp()];
            let t = y[0] + y[1] + y[2];
            let u = [hh * y[0] / t, hh * y[1] / t, hh * y[2] / t];
            best = f64::min(best, (0..3).map(|i| u[i] * ex[G][i]).sum());
            pts.push(u);
        }
        let (mut k, mut prev) = (0.0, usize::MAX);
        for w in &ex {
            let (mut b, mut a) = (f64::INFINITY, 0);
            for (i, u) in pts.iter().enumerate() { let s = u[0] * w[0] + u[1] * w[1] + u[2] * w[2]; if s < b { b = s; a = i; } }
            if prev != usize::MAX && a != prev { k += 1.0; }
            prev = a;
        }
        c += k; c2 += k * k;
    }
    let q = reps3 as f64; let mean = c / q;
    println!("B. three dimensions, tau in [0,1]: changes {:.4} +- {:.4}, formula 0.8800", mean, ((c2 / q - mean * mean) / q).sqrt());
}
